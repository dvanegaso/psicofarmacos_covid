# funciones comunes de los scripts de series interrumpidas (DHD)
# se carga con source("funciones_comunes.R") despues de fijar el directorio de trabajo
# la usan: regresion_NW.R, series_interrumpidas_arima.R, contrafactual_autoarima.R y
#          comparacion_predicciones.R

############################################################
######################## UTILIDADES ########################
############################################################

# terminos de fourier de periodo 12 a partir del indice mensual
terminos_fourier = function(indice, K, periodo = 12) {

  stopifnot(K >= 1, K <= periodo / 2)

  S = lapply(1:K, function(k) {
    arg = 2 * pi * k * indice / periodo
    if (2 * k == periodo) {
      # en el armonico k = periodo/2 el seno es nulo: solo se usa el coseno
      out = cbind(cos(arg))
      colnames(out) = paste0("cos", k)
    } else {
      out = cbind(sin(arg), cos(arg))
      colnames(out) = paste0(c("sen", "cos"), k)
    }
    out
  })

  do.call(cbind, S)
}

# nombre seguro para archivo
nombre_archivo = function(x) gsub("[^[:alnum:] _-]", "_", x)

# orden ARIMA como texto
orden_arima = function(m) {
  a = m$arma # p, q, P, Q, periodo, d, D
  sprintf("(%d,%d,%d)(%d,%d,%d)[%d]", a[1], a[6], a[2], a[3], a[7], a[4], a[5])
}

# rango de fechas donde una indicadora vale 1 / TRUE
rango_fechas = function(ind, fechas) {
  ind = as.logical(ind)
  if (any(ind, na.rm = TRUE)) range(fechas[which(ind)]) else NULL
}

# rezago recomendado y matriz de covarianza Newey-West de un lm (Bartlett, sin prewhitening)
rezago_nw = function(n) floor(4 * (n / 100)^(2 / 9))

vcov_nw = function(modelo, L = NULL) {
  if (is.null(L)) L = rezago_nw(nobs(modelo))
  sandwich::NeweyWest(modelo, lag = L, prewhite = FALSE, adjust = TRUE)
}

# evalua una prueba y devuelve NA si falla (series cortas, paquete ausente, etc.)
seguro = function(expr) tryCatch(expr, error = function(e) NA_real_)

############################################################
################ GRAFICO DIAGNOSTICO (R BASE) ##############
############################################################

# seis paneles: qqplot (o envelope si es lm y glmtoolbox esta instalado), residuales en el tiempo,
# ACF, PACF, residuales vs ajustados y p-valores de Ljung-Box por rezago
# se muestra en pantalla y, si se da ruta, se guarda en png
grafico_diagnostico = function(res, titulo, ruta = NULL, ajustados = NULL, fitdf = 0,
                               lag_max = 24, modelo_lm = NULL, nivel = 0.05) {

  res = as.numeric(res)

  dibuja = function() {
    op = par(mfrow = c(3, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
    on.exit(par(op))

    # 1. normalidad
    usa_env = !is.null(modelo_lm) && requireNamespace("glmtoolbox", quietly = TRUE)
    ok_env  = usa_env && !inherits(try(glmtoolbox::envelope(modelo_lm), silent = TRUE), "try-error")
    if (!ok_env) {
      qqnorm(res, main = "Grafico cuantil-cuantil",
             xlab = "Cuantiles teoricos", ylab = "Cuantiles muestrales"); qqline(res, col = "red")
    }

    # 2. residuales en el tiempo
    plot(res, type = "l", main = "Residuales en el tiempo", xlab = "Mes (indice)", ylab = "Residual")
    abline(h = 0, lty = 2)
    abline(h = c(-2, 2) * sd(res), lty = 3, col = "grey50")

    # 3 y 4. autocorrelacion
    acf(res,  lag.max = lag_max, main = "ACF de los residuales")
    pacf(res, lag.max = lag_max, main = "PACF de los residuales")

    # 5. homocedasticidad
    if (!is.null(ajustados)) {
      plot(as.numeric(ajustados), res, main = "Residuales vs ajustados",
           xlab = "Ajustados (escala log)", ylab = "Residual", pch = 19, cex = 0.6)
      abline(h = 0, lty = 2)
      lines(lowess(as.numeric(ajustados), res), col = "red")
    } else {
      hist(res, freq = FALSE, main = "Histograma de los residuales", xlab = "Residual", col = "grey85")
      curve(dnorm(x, mean(res), sd(res)), add = TRUE, col = "red")
    }

    # 6. Ljung-Box por rezago
    rez = (fitdf + 1):lag_max
    pv  = sapply(rez, function(l) Box.test(res, lag = l, type = "Ljung-Box", fitdf = fitdf)$p.value)
    plot(rez, pv, ylim = c(0, 1), pch = 19, main = "p-valores de Ljung-Box",
         xlab = "Rezago", ylab = "p-valor")
    abline(h = nivel, lty = 2, col = "blue")

    mtext(titulo, outer = TRUE, font = 2)
  }

  dibuja()

  if (!is.null(ruta)) {
    png(ruta, width = 2400, height = 3000, res = 300)
    dibuja()
    dev.off()
  }

  invisible(NULL)
}

############################################################
################ PRUEBAS DE HIPOTESIS ######################
############################################################

# cada prueba devuelve una fila: seccion, prueba, H0, estadistico, p-valor y alerta
# alerta = TRUE cuando el resultado le quita validez al modelo (al nivel 5%)
fila_prueba = function(seccion, prueba, h0, estadistico, p_valor, alerta = NULL, nivel = 0.05) {
  if (is.null(alerta)) alerta = !is.na(p_valor) && p_valor < nivel
  data.frame(seccion = seccion, prueba = prueba, H0 = h0,
             estadistico = as.numeric(estadistico)[1], p_valor = as.numeric(p_valor)[1],
             alerta = alerta)
}

asimetria = function(x) { x = x - mean(x); mean(x^3) / mean(x^2)^1.5 }
curtosis  = function(x) { x = x - mean(x); mean(x^4) / mean(x^2)^2 }   # Pearson (normal = 3)

# ARCH-LM de Engle: e^2 sobre sus rezagos, n R^2 ~ chi2(rezagos)
arch_lm = function(res, rezagos = 12) {
  E   = embed(res^2, rezagos + 1)
  fit = lm(E[, 1] ~ E[, -1])
  est = nrow(E) * summary(fit)$r.squared
  c(estadistico = est, p_valor = pchisq(est, rezagos, lower.tail = FALSE))
}

# modulo minimo de las raices AR y MA (incluye la parte estacional expandida); > 1 es lo deseado
raices_arima = function(modelo) {
  minmod = function(coefs) {
    coefs = as.numeric(coefs)
    while (length(coefs) > 0 && abs(coefs[length(coefs)]) < 1e-10) coefs = coefs[-length(coefs)]
    if (length(coefs) == 0) return(Inf)
    min(Mod(polyroot(c(1, coefs))))
  }
  c(ar = minmod(-modelo$model$phi), ma = minmod(modelo$model$theta))
}

# pruebas comunes sobre un vector de residuales
pruebas_residuales = function(res, fitdf = 0) {

  n  = length(res)
  k  = floor(n / 3)
  lb = function(l) seguro(Box.test(res, lag = l, type = "Ljung-Box", fitdf = fitdf))

  lb12 = lb(12); lb24 = lb(24)
  ml12 = seguro(Box.test(res^2, lag = 12, type = "Ljung-Box"))
  arch = seguro(arch_lm(res, 12))
  vt   = seguro(var.test(res[1:k], res[(n - k + 1):n]))
  kp   = seguro(suppressWarnings(tseries::kpss.test(res, null = "Level")))
  adf  = seguro(suppressWarnings(tseries::adf.test(res)))
  jb   = seguro(tseries::jarque.bera.test(res))

  pv = function(x) if (is.list(x)) x$p.value else NA_real_
  st = function(x) if (is.list(x)) x$statistic else NA_real_

  rbind(
    fila_prueba("Normalidad", "Shapiro-Wilk",      "Residuales normales", seguro(shapiro.test(res)$statistic), seguro(shapiro.test(res)$p.value)),
    fila_prueba("Normalidad", "Anderson-Darling",  "Residuales normales", seguro(nortest::ad.test(res)$statistic), seguro(nortest::ad.test(res)$p.value)),
    fila_prueba("Normalidad", "Lilliefors (K-S)",  "Residuales normales", seguro(nortest::lillie.test(res)$statistic), seguro(nortest::lillie.test(res)$p.value)),
    fila_prueba("Normalidad", "Jarque-Bera",       "Residuales normales", st(jb), pv(jb)),
    fila_prueba("Autocorrelacion", "Ljung-Box (12)", "Sin autocorrelacion hasta el rezago 12", st(lb12), pv(lb12)),
    fila_prueba("Autocorrelacion", "Ljung-Box (24)", "Sin autocorrelacion hasta el rezago 24", st(lb24), pv(lb24)),
    fila_prueba("Heterocedasticidad", "McLeod-Li (12)", "Sin autocorrelacion en los residuales al cuadrado", st(ml12), pv(ml12)),
    fila_prueba("Heterocedasticidad", "ARCH-LM (12)",   "Sin efectos ARCH", if (is.numeric(arch)) arch[1] else NA, if (is.numeric(arch)) arch[2] else NA),
    fila_prueba("Heterocedasticidad", "F primer vs ultimo tercio", "Varianza constante en el tiempo", st(vt), pv(vt)),
    fila_prueba("Estacionariedad", "KPSS (nivel)", "Residuales estacionarios", st(kp), pv(kp)),
    # en ADF la H0 es la raiz unitaria: la alerta es NO rechazarla
    fila_prueba("Estacionariedad", "Dickey-Fuller aumentada", "Raiz unitaria (no estacionario)", st(adf), pv(adf),
                alerta = !is.na(pv(adf)) && pv(adf) >= 0.05)
  )
}

# bateria para la regresion lineal (lm) estimada por MCO con inferencia Newey-West
pruebas_lm = function(modelo) {

  res = as.numeric(residuals(modelo))
  n   = length(res)

  dw    = seguro(lmtest::dwtest(modelo))
  bg1   = seguro(lmtest::bgtest(modelo, order = 1))
  bg12  = seguro(lmtest::bgtest(modelo, order = 12))
  bp    = seguro(lmtest::bptest(modelo))
  reset = seguro(lmtest::resettest(modelo, power = 2:3, type = "fitted"))

  # White y Goldfeld-Quandt con skedastic si esta instalado; si no, equivalentes de lmtest
  if (requireNamespace("skedastic", quietly = TRUE)) {
    wh = seguro(skedastic::white(modelo)); gq = seguro(skedastic::goldfeld_quandt(modelo))
    wh_st = seguro(wh$statistic); wh_p = seguro(wh$p.value)
    gq_st = seguro(gq$statistic); gq_p = seguro(gq$p.value)
  } else {
    f  = fitted(modelo)
    wh = seguro(lmtest::bptest(modelo, ~ f + I(f^2)))
    gq = seguro(lmtest::gqtest(modelo))
    wh_st = seguro(wh$statistic); wh_p = seguro(wh$p.value)
    gq_st = seguro(gq$statistic); gq_p = seguro(gq$p.value)
  }

  # multicolinealidad (no es prueba de hipotesis: alerta si VIF > 10)
  vif = seguro(car::vif(modelo))
  vif_max = if (all(is.na(vif))) NA_real_ else max(vif, na.rm = TRUE)

  # observaciones influyentes (Cook > 4/n): alerta si superan el 5% de la muestra
  n_cook = sum(cooks.distance(modelo) > 4 / n, na.rm = TRUE)

  pv = function(x) if (is.list(x)) x$p.value else NA_real_
  st = function(x) if (is.list(x)) x$statistic else NA_real_

  base = pruebas_residuales(res, fitdf = 0)

  rbind(
    base[base$seccion == "Normalidad", ],
    fila_prueba("Autocorrelacion", "Durbin-Watson",          "Sin autocorrelacion de orden 1", st(dw), pv(dw)),
    fila_prueba("Autocorrelacion", "Breusch-Godfrey (1)",    "Sin autocorrelacion de orden 1", st(bg1), pv(bg1)),
    fila_prueba("Autocorrelacion", "Breusch-Godfrey (12)",   "Sin autocorrelacion hasta el orden 12", st(bg12), pv(bg12)),
    base[base$seccion == "Autocorrelacion", ],
    fila_prueba("Heterocedasticidad", "Breusch-Pagan",   "Homocedasticidad", st(bp), pv(bp)),
    fila_prueba("Heterocedasticidad", "White",           "Homocedasticidad", wh_st, wh_p),
    fila_prueba("Heterocedasticidad", "Goldfeld-Quandt", "Homocedasticidad", gq_st, gq_p),
    base[base$prueba == "ARCH-LM (12)", ],
    fila_prueba("Especificacion", "RESET de Ramsey (2:3)", "Forma funcional correcta", st(reset), pv(reset)),
    base[base$seccion == "Estacionariedad", ],
    fila_prueba("Multicolinealidad", "VIF maximo", "VIF <= 10", vif_max, NA, alerta = !is.na(vif_max) && vif_max > 10),
    fila_prueba("Influencia", "Obs. con Cook > 4/n", "Pocas observaciones influyentes", n_cook, NA,
                alerta = n_cook > 0.05 * n)
  )
}

# residuales y ajustados utiles de un Arima: descarta los primeros d + D * periodo, que corresponden a la
# inicializacion de las diferencias (en un SARIMA con D = 1 los 12 primeros residuales son casi cero y
# falsean las pruebas de normalidad y de varianza, y el remuestreo de innovaciones)
n_inicial_arima  = function(m) m$arma[6] + m$arma[7] * m$arma[5]
recorta_inicial  = function(x, m) { x = as.numeric(x); k = n_inicial_arima(m); if (k > 0) x[-(1:k)] else x }
residuales_arima = function(m) recorta_inicial(residuals(m), m)
ajustados_arima  = function(m) recorta_inicial(fitted(m), m)

# bateria para modelos ARIMA (con o sin regresores)
pruebas_arima = function(modelo) {

  res   = residuales_arima(modelo)
  fitdf = sum(modelo$arma[1:4])
  rz    = raices_arima(modelo)
  tm    = seguro(t.test(res))

  rbind(
    pruebas_residuales(res, fitdf = fitdf),
    fila_prueba("Media de residuales", "t de media cero", "Media de los residuales = 0",
                seguro(tm$statistic), seguro(tm$p.value)),
    fila_prueba("Estacionariedad / invertibilidad", "Modulo minimo raices AR", "> 1 (estacionario)",
                rz["ar"], NA, alerta = rz["ar"] <= 1.01),
    fila_prueba("Estacionariedad / invertibilidad", "Modulo minimo raices MA", "> 1 (invertible)",
                rz["ma"], NA, alerta = rz["ma"] <= 1.01)
  )
}

# imprime la tabla de pruebas con la estructura de siempre y agrega los momentos
imprime_pruebas = function(tabla, titulo, res) {

  cat("--------------------------------------------------------------\n", titulo, "\n", sep = "")
  for (s in unique(tabla$seccion)) {
    cat(" Pruebas de ", s, ":\n", sep = "")
    tb = tabla[tabla$seccion == s, ]
    for (j in seq_len(nrow(tb))) {
      valor = if (is.na(tb$p_valor[j])) sprintf("valor = %.4f", tb$estadistico[j])
              else sprintf("p = %.4f", tb$p_valor[j])
      cat(sprintf("   %-32s %-16s %s\n", paste0(tb$prueba[j], ":"), valor,
                  if (isTRUE(tb$alerta[j])) "<-- revisar" else ""))
    }
  }
  cat(" Momentos de los Residuales:\n",
      sprintf("   %-32s %.4f\n", "Asimetria:", asimetria(res)),
      sprintf("   %-32s %.4f\n", "Kurtosis (normal = 3):", curtosis(res)),
      "--------------------------------------------------------------\n", sep = "")
}

############################################################
############ SIGNIFICANCIA DE LOS EVENTOS ##################
############################################################

estrellas = function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
         ifelse(p < 0.05, "*", ifelse(p < 0.1, ".", "")))))
}

# tabla estandar en escala log: termino, estimacion, error estandar, estadistico, p-valor e IC
tabla_coef = function(est, se, estadistico, p, li, ls) {
  data.frame(termino = names(est), estimacion = as.numeric(est), error_est = as.numeric(se),
             estadistico = as.numeric(estadistico), p_valor = as.numeric(p),
             li = as.numeric(li), ls = as.numeric(ls), row.names = names(est))
}

# coeficientes de un lm con errores estandar Newey-West (t con df.residual grados de libertad)
tabla_nw = function(modelo, L = NULL, nivel = 0.95) {
  V  = vcov_nw(modelo, L)
  ct = lmtest::coeftest(modelo, vcov. = V)
  ic = lmtest::coefci(modelo, vcov. = V, level = nivel)
  tabla_coef(ct[, 1], ct[, 2], ct[, 3], ct[, 4], ic[, 1], ic[, 2])
}

# coeficientes de un Arima con IC y prueba z bajo normalidad asintotica
tabla_arima = function(modelo, nivel = 0.95) {
  est = coef(modelo)
  se  = sqrt(diag(modelo$var.coef))
  z   = qnorm(1 - (1 - nivel) / 2)
  tabla_coef(est, se, est / se, 2 * pnorm(-abs(est / se)), est - z * se, est + z * se)
}

# una fila por principio activo y evento: razon exp(b), IC, cambio porcentual, p-valor y estrellas
# (toma todas las columnas de la tabla; las columnas li* / ls* se pasan a escala de razon con exp())
resumen_eventos = function(tablas, eventos, modelo) {

  plantilla = NULL
  for (tb in tablas) if (!is.null(tb)) { plantilla = tb[1, , drop = FALSE]; break }

  bind_rows(lapply(eventos, function(v) {
    bind_rows(lapply(names(tablas), function(p) {
      tb = tablas[[p]]
      if (!is.null(tb) && v %in% rownames(tb)) {
        fila = tb[v, , drop = FALSE]
      } else {
        # el evento no entro al modelo de ese principio
        fila = plantilla
        fila[1, sapply(fila, is.numeric)] = NA
        fila[1, !sapply(fila, is.numeric)] = NA
      }
      cbind(data.frame(evento = v, modelo = modelo, principio = p), fila, row.names = NULL)
    }))
  })) %>%
    select(-any_of(c("termino", "estadistico"))) %>%
    rename(b = estimacion) %>%
    mutate(across(matches("^(li|ls)(_|$)"), exp),
           razon         = exp(b),
           cambio_pct    = 100 * (razon - 1),
           cambio_pct_li = 100 * (li - 1),
           cambio_pct_ls = 100 * (ls - 1),
           signif        = estrellas(p_valor),
           significativo = factor(ifelse(!is.na(p_valor) & p_valor < 0.05, "Si", "No"),
                                  levels = c("No", "Si")))
}

############################################################
############ BOOTSTRAP DE LOS COEFICIENTES #################
############################################################

# errores estandar Newey-West a partir de X y los residuales (Bartlett, sin prewhitening, ajuste n/(n-k));
# equivale a sandwich::NeweyWest(lag = L, prewhite = FALSE, adjust = TRUE) y se usa dentro de las replicas
se_nw_matriz = function(X, r, L, XtXi = solve(crossprod(X))) {
  n = nrow(X); k = ncol(X)
  u = X * r
  S = crossprod(u)
  if (L > 0) for (l in 1:L) {
    G = crossprod(u[(l + 1):n, , drop = FALSE], u[1:(n - l), , drop = FALSE])
    S = S + (1 - l / (L + 1)) * (G + t(G))
  }
  sqrt(pmax(diag(XtXi %*% S %*% XtXi) * n / (n - k), 0))
}

# combina la inferencia asintotica con la bootstrap de cada coeficiente
#   ta     : tabla asintotica (tabla_nw o tabla_arima)
#   Bb, Bs : matrices coeficientes x replicas con b* y su error estandar asintotico se* en cada replica
# bootstrap-t: t* = (b* - b) / se*; IC = [b - q(1 - a) se, b - q(a) se]; p = P(|t*| >= |b / se|)
# las columnas principales (error_est, p_valor, li, ls) salen del bootstrap-t, salvo en los terminos de
# 'usar_asintotico' (p. ej. el pulso, que depende de un solo mes), donde se deja la inferencia asintotica
inferencia_boot = function(ta, Bb, Bs, nivel = 0.95, usar_asintotico = character(0),
                           nombre_asintotico = "asintotico") {

  a  = (1 - nivel) / 2
  tr = rownames(ta)

  bt = bind_rows(lapply(tr, function(k) {
    b  = ta[k, "estimacion"]; se = ta[k, "error_est"]
    bs = if (k %in% rownames(Bb)) Bb[k, ] else NA_real_
    ss = if (k %in% rownames(Bs)) Bs[k, ] else NA_real_
    ok = is.finite(bs) & is.finite(ss) & ss > 0
    if (sum(ok) < 10 || !is.finite(se)) {
      return(data.frame(se_boot = NA_real_, li_boot_t = NA_real_, ls_boot_t = NA_real_,
                        li_perc = NA_real_, ls_perc = NA_real_, p_boot = NA_real_, n_boot = sum(ok)))
    }
    t  = (bs[ok] - b) / ss[ok]
    q  = quantile(t, c(1 - a, a), names = FALSE)
    data.frame(se_boot   = sd(bs[ok]),
               li_boot_t = b - q[1] * se,
               ls_boot_t = b - q[2] * se,
               li_perc   = quantile(bs[ok], a, names = FALSE),
               ls_perc   = quantile(bs[ok], 1 - a, names = FALSE),
               p_boot    = min(1, (1 + sum(abs(t) >= abs(b / se))) / (sum(ok) + 1)),
               n_boot    = sum(ok))
  }))

  asin = tr %in% usar_asintotico
  data.frame(termino    = tr,
             estimacion = ta$estimacion,
             error_est  = ifelse(asin, ta$error_est, bt$se_boot),
             p_valor    = ifelse(asin, ta$p_valor,   bt$p_boot),
             li         = ifelse(asin, ta$li,        bt$li_boot_t),
             ls         = ifelse(asin, ta$ls,        bt$ls_boot_t),
             metodo_ic  = ifelse(asin, nombre_asintotico, "bootstrap-t"),
             se_asint = ta$error_est, p_asint = ta$p_valor, li_asint = ta$li, ls_asint = ta$ls,
             bt, row.names = tr)
}

# percentiles de trayectorias bootstrap (meses x replicas, escala log) en escala original
percentiles_exp = function(M, nivel = 0.95) {
  a  = (1 - nivel) / 2
  ok = colSums(!is.finite(M)) == 0
  list(li = exp(apply(M[, ok, drop = FALSE], 1, quantile, probs = a)),
       ls = exp(apply(M[, ok, drop = FALSE], 1, quantile, probs = 1 - a)),
       n_ok = sum(ok))
}

############################################################
############ BOOTSTRAP DEL CONTRAFACTUAL ###################
############################################################

# IC de confianza del contrafactual (solo incertidumbre de los parametros) por bootstrap basado en el
# modelo, con el mismo criterio en los tres metodos:
#   regresion : y* = X b + e*, con e* por bloques circulares de los residuales (conserva la autocorrelacion)
#   ARIMA     : y* simulada del modelo ajustado con innovaciones remuestreadas (los residuales ARMA son
#               ~ independientes); se reajusta con el orden FIJO y los parametros nuevos se aplican a la
#               serie observada para obtener el contrafactual
# el IC es percentil sobre log(contrafactual*); el punto es la estimacion original

# largo de bloque por defecto: n^(1/3)
largo_bloque = function(n) max(2, ceiling(n^(1 / 3)))

# remuestreo por bloques circulares de largo l
remuestreo_bloques = function(e, l) {
  n  = length(e)
  k  = ceiling(n / l)
  ini = sample.int(n, k, replace = TRUE)
  idx = as.vector(sapply(ini, function(s) ((s - 1 + 0:(l - 1)) %% n) + 1))
  e[idx[1:n]]
}

# repite f(r) B veces y devuelve una matriz meses x replicas
#   n_nucleos = 1 : secuencial
#   n_nucleos > 1 : en paralelo; fork en Linux / macOS y cluster PSOCK en Windows (se exportan los objetos
#                   del entorno global y se cargan forecast y dplyr en cada proceso; semilla reproducible)
replica_boot = function(B, f, n_nucleos = 1) {
  if (n_nucleos > 1 && .Platform$OS.type != "windows") {
    out = parallel::mclapply(1:B, f, mc.cores = n_nucleos, mc.set.seed = TRUE)
  } else if (n_nucleos > 1) {
    cl = parallel::makeCluster(n_nucleos)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterExport(cl, ls(globalenv()), envir = globalenv())
    parallel::clusterEvalQ(cl, { suppressMessages({ library(forecast); library(dplyr) }); NULL })
    parallel::clusterSetRNGStream(cl, sample.int(.Machine$integer.max, 1))
    out = parallel::parLapply(cl, 1:B, f)
  } else {
    out = lapply(1:B, f)
  }
  do.call(cbind, out)
}

# nucleos por defecto: todos menos uno
nucleos_disponibles = function() max(1, parallel::detectCores(logical = FALSE) - 1, na.rm = TRUE)

# resume la matriz de log(contrafactual*) en IC percentil, error estandar (escala log) y replicas validas
resumen_boot = function(M, nivel = 0.95) {
  a  = (1 - nivel) / 2
  ok = colSums(is.na(M)) == 0
  M  = M[, ok, drop = FALSE]
  list(li     = exp(apply(M, 1, quantile, probs = a)),
       ls     = exp(apply(M, 1, quantile, probs = 1 - a)),
       se_log = apply(M, 1, sd),
       n_ok   = sum(ok),
       M      = M)
}

# p-valor bootstrap del observado frente al contrafactual (percentil, bilateral)
p_boot = function(M, observado) {
  sapply(seq_len(nrow(M)), function(j) {
    x = M[j, ]; o = log(observado[j])
    min(1, 2 * min((1 + sum(x >= o)) / (length(x) + 1), (1 + sum(x <= o)) / (length(x) + 1)))
  })
}

# tabla estandar del contrafactual con IC bootstrap y efecto observado / contrafactual
# (el observado se toma como fijo: el IC del efecto viene del IC del contrafactual)
tabla_cf_boot = function(principio, d, contrafactual, rb, metodo) {
  out = data.frame(principio = principio, metodo = metodo, indice = d$indice, fecha = d$fecha,
                   observado = d$DHDt, contrafactual = contrafactual,
                   cf_li = rb$li, cf_ls = rb$ls, se_log = rb$se_log, n_boot = rb$n_ok)
  out$razon         = out$observado / out$contrafactual
  out$razon_li      = out$observado / out$cf_ls
  out$razon_ls      = out$observado / out$cf_li
  out$cambio_pct    = 100 * (out$razon    - 1)
  out$cambio_pct_li = 100 * (out$razon_li - 1)
  out$cambio_pct_ls = 100 * (out$razon_ls - 1)
  out$p_valor       = p_boot(rb$M, out$observado)
  out$signif        = estrellas(out$p_valor)
  out
}

# multiplicadores del wild bootstrap (media 0, varianza 1)
#   rademacher : +1 / -1 con probabilidad 1/2
#   mammen     : (1 - sqrt(5)) / 2 con prob. (sqrt(5) + 1) / (2 sqrt(5)) y (1 + sqrt(5)) / 2 si no
#                (conserva tambien el tercer momento: util con residuales asimetricos)
#   dependiente: si se da l, normales con covarianza de Bartlett de ancho l (Shao, 2010): media movil de
#                l normales independientes / sqrt(l); conserva la autocorrelacion hasta el rezago l - 1
multiplicadores = function(n, tipo = "rademacher", l = NULL) {
  if (!is.null(l)) {
    z = rnorm(n + l - 1)
    return(as.numeric(stats::filter(z, rep(1, l) / sqrt(l), sides = 1))[l:(n + l - 1)])
  }
  if (tipo == "mammen") {
    a = (1 - sqrt(5)) / 2; b = (1 + sqrt(5)) / 2
    return(ifelse(runif(n) < (sqrt(5) + 1) / (2 * sqrt(5)), a, b))
  }
  sample(c(-1, 1), n, replace = TRUE)
}

# innovaciones de una replica, en el orden del tiempo
#   iid      : remuestreo independiente de los residuales utiles centrados (varianza constante)
#   wild     : cada residual se queda en su mes y se multiplica por un multiplicador independiente
#              (conserva la varianza de cada mes: heterocedasticidad)
#   wild_dep : igual, con multiplicadores dependientes (conserva ademas la autocorrelacion remanente)
# los meses de inicializacion (d + D * periodo) toman un residual util al azar
innovaciones_boot = function(m, esquema = "iid", multiplicador = "rademacher", l = NULL) {
  r    = as.numeric(residuals(m))
  n    = length(r)
  k    = n_inicial_arima(m)
  util = residuales_arima(m)
  if (esquema == "iid") return(sample(util - mean(util), n, replace = TRUE))
  if (k > 0) r[1:k] = sample(util, k, replace = TRUE)
  v = if (esquema == "wild_dep") multiplicadores(n, l = if (is.null(l)) largo_bloque(n) else l)
      else multiplicadores(n, multiplicador)
  r * v
}

# innovaciones futuras para una trayectoria de pronostico (remuestreo de los residuales utiles)
innovaciones_futuras = function(m, h) {
  util = residuales_arima(m)
  sample(util - mean(util), h, replace = TRUE)
}

# reajusta un Arima con el mismo orden sobre una serie simulada y aplica los parametros a la serie
# observada y; devuelve list(fit = modelo reajustado sobre y*, fo = parametros de fit filtrados sobre y)
# o NULL si el ajuste falla
reajuste_boot_arima = function(m, y, xreg = NULL, esquema = "iid", multiplicador = "rademacher", l = NULL) {

  a   = m$arma  # p, q, P, Q, periodo, d, D
  cf  = names(coef(m))
  ys  = simulate(m, nsim = length(y), future = FALSE, xreg = xreg,
                 innov = innovaciones_boot(m, esquema, multiplicador, l))
  ys  = ts(as.numeric(ys), start = start(y), frequency = frequency(y))

  fit = tryCatch(
    Arima(ys, order = c(a[1], a[6], a[2]),
          seasonal = list(order = c(a[3], a[7], a[4]), period = a[5]),
          xreg = xreg, include.mean = "intercept" %in% cf, include.drift = "drift" %in% cf),
    error = function(e) NULL)
  if (is.null(fit)) return(NULL)

  fo = tryCatch(Arima(y, xreg = xreg, model = fit), error = function(e) NULL)
  if (is.null(fo)) return(NULL)

  list(fit = fit, fo = fo)
}

############################################################
################ GRAFICOS GGPLOT (SIGNIFICANCIA) ###########
############################################################

# tema comun de los graficos para documento
theme_tesis = function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          legend.position  = "bottom",
          legend.title     = element_blank(),
          plot.title       = element_text(face = "bold"),
          plot.caption     = element_text(colour = "grey30", hjust = 0),
          strip.text       = element_text(face = "bold"))
}

# guarda un ggplot en los formatos pedidos (usa 'formatos' y 'dpi_fig' del script si existen)
guarda_gg = function(g, nombre, dir, ancho = 8, alto = 4.5,
                     formatos = get0("formatos", envir = globalenv(), ifnotfound = "png"),
                     dpi = get0("dpi_fig", envir = globalenv(), ifnotfound = 300)) {
  for (fmt in formatos) {
    ggsave(filename = file.path(dir, paste0(nombre_archivo(nombre), ".", fmt)),
           plot = g, width = ancho, height = alto, dpi = dpi,
           device = if (fmt == "pdf") cairo_pdf else NULL, bg = "white")
  }
}

# forest de un evento en un modelo: razon con IC, color por significancia y etiqueta con
# cambio porcentual, p-valor y estrellas
grafico_signif = function(df, titulo, subtitulo = NULL, eje_x, orden = NULL) {

  df = df[!is.na(df$razon), ]
  if (is.null(orden)) orden = sort(unique(df$principio))
  df$principio = factor(df$principio, levels = rev(orden))
  df$etiqueta  = sprintf("%+.1f%%  p %s %s", df$cambio_pct,
                         ifelse(df$p_valor < 0.001, "< 0.001", sprintf("= %.3f", df$p_valor)), df$signif)

  # metodo del IC: bootstrap-t salvo los terminos marcados como asintoticos (se senalan con una daga)
  nota_metodo = ""
  if ("metodo_ic" %in% names(df)) {
    asin = !is.na(df$metodo_ic) & df$metodo_ic != "bootstrap-t"
    df$etiqueta[asin] = paste(df$etiqueta[asin], "\u2020")
    nota_metodo = if (any(asin)) "\n\u2020 IC y p-valor asintoticos; resto: bootstrap-t." else "\nIC y p-valor: bootstrap-t."
  }

  ggplot(df, aes(y = principio, x = razon, xmin = li, xmax = ls, colour = significativo)) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    geom_errorbar(width = 0.3) +
    geom_point(size = 2) +
    geom_text(aes(x = ls, label = etiqueta), hjust = -0.1, size = 3, show.legend = FALSE) +
    scale_x_log10(expand = expansion(mult = c(0.05, 0.45))) +
    scale_colour_manual(values = c("No" = "grey50", "Si" = "firebrick"),
                        labels = c("No" = "No significativo (p >= 0.05)", "Si" = "Significativo (p < 0.05)"),
                        drop = FALSE) +
    labs(title = titulo, subtitle = subtitulo, x = eje_x, y = NULL,
         caption = paste0("Etiqueta: cambio porcentual sobre DHD, p-valor y significancia ",
                          "(*** < 0.001, ** < 0.01, * < 0.05, . < 0.1).", nota_metodo)) +
    theme_tesis()
}
