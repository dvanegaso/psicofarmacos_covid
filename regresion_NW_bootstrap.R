# analisis de series temporales: regresion segmentada con errores Newey-West

rm(list = ls())

library(dplyr)
library(sandwich)
library(lmtest)
library(ggplot2)

#
# v1.1: wild bootstrap dependiente (Shao, 2010) como esquema principal: cada residual queda en su mes y los
#       multiplicadores correlacionados conservan la autocorrelacion, de modo que el remuestreo reproduce la
#       heterocedasticidad por periodo que detecta Goldfeld-Quandt; los bloques circulares pasan a la
#       sensibilidad (esquema x ancho de 3, 5 y 8 meses)
# v1.0: inferencia bootstrap-t de los coeficientes (bloques circulares de residuales; en cada replica se
#       recalcula el error estandar Newey-West); se reportan tambien los IC y p-valores asintoticos NW y el
#       IC percentil; sensibilidad al largo del bloque (3, 5 y 8 meses); proyeccion 2023-2025 del modelo
#       base con intervalo de prediccion bootstrap (parametros y ruido futuro), guardada en proy_boot_reg;
#       las mismas replicas dan el IC del contrafactual; carpetas graficos diagnosticos/regresion y
#       graficos significancia/regresion
# v0.9: contrafactual del modelo base con IC de confianza bootstrap (bloques circulares de residuales)
#       desde marzo de 2020, guardado en cf_boot_reg
# v0.8: el script solo muestra los graficos diagnosticos (R base, 6 paneles) con la bateria de pruebas;
#       modelo base (2017-2022) y modelo de la serie completa (2017-2025, con desabastecimiento);
#       significancia de cada evento con un grafico por evento y por modelo (se guardan, no se muestran);
#       pruebas agregadas: Durbin-Watson con p-valor, Breusch-Godfrey de orden 1 y 12, Ljung-Box 12 y 24,
#       ARCH-LM, RESET, KPSS, ADF, VIF y Cook; modelos y tablas en salidas/modelos_regresion_NW.RData
# v0.7: graficos para tesis con predict bajo Newey-West; graficos diagnosticos guardados
# v0.6: coeficientes exponenciados, data frame de IC por covariable y graficos tipo forest
# v0.5: Newey-West con lm() + sandwich (gls no es compatible con sandwich)
# v0.4: terminos de fourier, gls (nlme), qqnorm y lista de coeficientes con Newey-West
# v0.3: adicion de indicadoras para analiss
# v0.2: verificacion de la base con otros scripts
# v0.1: cargado y graficacion

# directorio del script en RStudio (desde Rscript se usa el directorio actual)
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
source("funciones_comunes.R")

load("Lista Principios DHD.RData")

lista_principio = names(principio)

############################################################
######################## PARAMETROS ########################
############################################################

K_fourier = 3    # armonicos de fourier para la estacionalidad anual (2K parametros; K <= 6)
L_nw      = NULL # rezago de Newey-West; NULL usa floor(4 * (T / 100)^(2 / 9))

n_ajuste  = 72   # modelo base: enero de 2017 a diciembre de 2022 (sin desabastecimiento)
n_val     = 108  # serie completa: hasta diciembre de 2025 (incluye desabastecimiento)
n_min_completa = 84  # la serie completa necesita datos al menos hasta diciembre de 2023
T_rampa   = 45   # cambio de pendiente: pmax(indice - 45, 0), positiva desde octubre de 2020
nivel_ic  = 0.95

# bootstrap (coeficientes, contrafactual y proyeccion salen de las mismas replicas)
T_pre_cf  = 38    # el contrafactual se reporta desde el mes siguiente (marzo de 2020), como en auto.arima
B_boot    = 1999  # replicas bootstrap; p-valor minimo 2/(B+1) ~ 0.001
esquema_boot = "wild_dep"  # "wild_dep" (wild dependiente, principal) o "bloques" (bloques circulares)
l_bloque  = NULL  # ancho de la ventana (wild dependiente) o largo del bloque; NULL usa n^(1/3) (5 meses)
esquemas_sens  = c("wild_dep", "bloques")  # esquemas de la sensibilidad de los coeficientes
l_sensibilidad = c(3, 5, 8)                 # anchos / largos de la sensibilidad
B_sens    = 999   # replicas por combinacion en la sensibilidad
semilla   = 2026
n_nucleos = 1     # > 1 corre en paralelo (la regresion es rapida: no hace falta)

dir_diagnostico = "graficos diagnosticos/regresion"
dir_signif      = "graficos significancia/regresion"
archivo_modelos = "salidas/modelos_regresion_NW.RData"
formatos        = c("png")  # c("png", "pdf") guarda tambien vectorial para LaTeX
dpi_fig         = 300

# eventos de intervencion (nombres de columna en los datos y de coeficiente en el modelo)
eventos_base     = c("pandemia1", "pandemia2", "rampa")
eventos_completa = c(eventos_base, "desabastecimiento")

titulos = c(pandemia1         = "Pandemia (fase 1)",
            pandemia2         = "Pandemia (fase 2)",
            rampa             = "Cambio de pendiente desde el mes 45 (razon mensual)",
            desabastecimiento = "Desabastecimiento")

etiqueta_modelo = c(base     = "Modelo base (enero de 2017 a diciembre de 2022)",
                    completa = "Serie completa (enero de 2017 a diciembre de 2025)")

dir.create("salidas",       showWarnings = FALSE)
dir.create(dir_diagnostico, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_signif,      showWarnings = FALSE, recursive = TRUE)

############################################################
######################## FUNCIONES #########################
############################################################

# ordena, convierte indicadoras a 0/1 y agrega rampa y terminos de fourier
prepara_datos = function(dat) {
  dat = as.data.frame(dat)
  dat = dat[order(dat$indice), ]
  dat$fecha             = as.Date(dat$fecha)
  dat$pandemia1         = as.numeric(dat$pandemia1)
  dat$pandemia2         = as.numeric(dat$pandemia2)
  dat$desabastecimiento = as.numeric(dat$desabastecimiento)
  dat$rampa             = pmax(dat$indice - T_rampa, 0)
  cbind(dat, terminos_fourier(dat$indice, K_fourier))
}

# log(DHDt) ~ tendencia + fourier + eventos (la formula vive en globalenv para no arrastrar datos al .RData)
formula_reg = function(eventos) {
  as.formula(paste("log(DHDt) ~ indice +",
                   paste(colnames(terminos_fourier(1, K_fourier)), collapse = " + "), "+",
                   paste(eventos, collapse = " + ")),
             env = globalenv())
}

# ajusta, muestra/guarda el diagnostico e imprime las pruebas
ajusta_reg = function(dat, eventos, nombre, archivo) {

  m   = lm(formula_reg(eventos), data = dat, na.action = na.omit)
  res = as.numeric(residuals(m))

  grafico_diagnostico(res, nombre, ruta = file.path(dir_diagnostico, archivo),
                      ajustados = fitted(m), fitdf = 0, modelo_lm = m)

  pr = pruebas_lm(m)
  imprime_pruebas(pr, nombre, res)

  list(modelo = m, pruebas = pr)
}

# bootstrap de residuales con X fija:
#   y* = X b + e*  ->  b* por MCO y se* Newey-West con los residuales de la replica
#   e* segun el esquema:
#     wild_dep : e*_t = e_t v_t, con v_t multiplicadores dependientes (Shao, 2010): cada residual queda en su
#                mes (conserva la heterocedasticidad por periodo) y los v_t correlacionados en una ventana de
#                ancho l conservan la autocorrelacion
#     bloques  : bloques circulares de largo l (conserva la autocorrelacion, no la varianza por periodo)
#   contrafactual* = X0 b* (eventos anulados) sobre d_cf
#   proyeccion*    = Xp b* + ruido futuro (bloques de residuales: los meses futuros no tienen residual
#                    propio que multiplicar) sobre d_proy -> intervalo de prediccion
boot_reg = function(m, B, l = NULL, d_cf = NULL, d_proy = NULL, esquema = esquema_boot) {

  X  = model.matrix(m)
  n  = nrow(X); k = ncol(X)
  b  = coef(m)
  e  = as.numeric(residuals(m))
  mu = as.numeric(X %*% b)
  L  = if (is.null(L_nw)) rezago_nw(n) else L_nw
  if (is.null(l)) l = largo_bloque(n)
  qx   = qr(X)
  XtXi = solve(crossprod(X))

  X0 = NULL; Xp = NULL
  if (!is.null(d_cf)) {
    X0 = model.matrix(delete.response(terms(m)), data = d_cf)
    X0[, intersect(colnames(X0), eventos_completa)] = 0
  }
  if (!is.null(d_proy)) Xp = model.matrix(delete.response(terms(m)), data = d_proy)
  nc = if (is.null(X0)) 0 else nrow(X0)
  np = if (is.null(Xp)) 0 else nrow(Xp)

  ruido = function(h) { v = numeric(0); while (length(v) < h) v = c(v, remuestreo_bloques(e, l)); v[1:h] }

  M = replica_boot(B, function(r) {
    es = if (esquema == "wild_dep") e * multiplicadores(n, l = l) else remuestreo_bloques(e, l)
    ys = mu + es
    bs = qr.coef(qx, ys)
    rs = ys - as.numeric(X %*% bs)
    c(bs, se_nw_matriz(X, rs, L, XtXi),
      if (nc > 0) as.numeric(X0 %*% bs),
      if (np > 0) as.numeric(Xp %*% bs) + ruido(np))
  }, n_nucleos)

  Bb = M[1:k, , drop = FALSE];           rownames(Bb) = names(b)
  Bs = M[(k + 1):(2 * k), , drop = FALSE]; rownames(Bs) = names(b)

  list(Bb = Bb, Bs = Bs,
       Mcf = if (nc > 0) M[2 * k + 1:nc, , drop = FALSE],
       Mp  = if (np > 0) M[2 * k + nc + 1:np, , drop = FALSE],
       cf_punto = if (nc > 0) exp(as.numeric(X0 %*% b)),
       p_punto  = if (np > 0) exp(as.numeric(Xp %*% b)))
}

############################################################
######################## MODELAMIENTO ######################
############################################################

modelo_base     = vector("list", length(lista_principio))
modelo_completa = vector("list", length(lista_principio))
datos_full      = vector("list", length(lista_principio))
diagnostico     = list()

for (i in 1:length(lista_principio)) {

  p = lista_principio[i]
  cat(i, ":", p, "...\n")

  dat_full = prepara_datos(principio[[i]])
  stopifnot(nrow(dat_full) >= n_ajuste)
  datos_full[[i]] = dat_full

  # modelo base: el desabastecimiento queda fuera de la ventana
  aj = ajusta_reg(dat_full[1:n_ajuste, ], eventos_base, paste(p, "- base"),
                  paste0(nombre_archivo(p), " - base.png"))
  modelo_base[[i]] = aj$modelo
  diagnostico[[length(diagnostico) + 1]] = cbind(principio = p, modelo = "base", aj$pruebas)

  # serie completa: agrega la indicadora de desabastecimiento
  if (nrow(dat_full) >= n_min_completa) {
    aj = ajusta_reg(dat_full[1:min(n_val, nrow(dat_full)), ], eventos_completa,
                    paste(p, "- serie completa"), paste0(nombre_archivo(p), " - completa.png"))
    modelo_completa[[i]] = aj$modelo
    diagnostico[[length(diagnostico) + 1]] = cbind(principio = p, modelo = "completa", aj$pruebas)
  } else {
    cat("Sin datos hasta el indice", n_min_completa, ": se omite la serie completa de", p, "\n")
  }
}

names(modelo_base)     = lista_principio
names(modelo_completa) = lista_principio
names(datos_full)      = lista_principio
diagnostico_reg = bind_rows(diagnostico)

############################################################
######################## BOOTSTRAP #########################
############################################################

# inferencia asintotica Newey-West (referencia)
tablas_asint_base     = lapply(modelo_base, tabla_nw, L = L_nw, nivel = nivel_ic)
tablas_asint_completa = lapply(Filter(Negate(is.null), modelo_completa), tabla_nw, L = L_nw, nivel = nivel_ic)

tablas_base = list(); tablas_completa = list()
cf_boot = list(); proy_boot = list()

set.seed(semilla)
for (p in lista_principio) {

  cat("Bootstrap:", p, "...\n")
  d = datos_full[[p]]
  d = d[1:min(n_val, nrow(d)), ]

  # modelo base: coeficientes, contrafactual (desde marzo de 2020) y proyeccion 2023-2025
  d_cf   = d[d$indice > T_pre_cf, ]
  d_proy = if (nrow(d) > n_ajuste) d[d$indice > n_ajuste, ] else NULL
  bt = boot_reg(modelo_base[[p]], B_boot, l_bloque, d_cf, d_proy)

  tablas_base[[p]] = inferencia_boot(tablas_asint_base[[p]], bt$Bb, bt$Bs, nivel_ic)
  tablas_base[[p]]$esquema_boot = esquema_boot
  cf_boot[[p]] = tabla_cf_boot(p, d_cf, bt$cf_punto, resumen_boot(bt$Mcf, nivel_ic),
                               "Regresion segmentada (Newey-West)")

  if (!is.null(d_proy)) {
    pc = percentiles_exp(bt$Mp, nivel_ic)
    proy_boot[[p]] = data.frame(principio = p, metodo = "Regresion segmentada (Newey-West)",
                                indice = d_proy$indice, fecha = d_proy$fecha, observado = d_proy$DHDt,
                                prediccion = bt$p_punto, pred_li = pc$li, pred_ls = pc$ls,
                                n_boot = pc$n_ok)
  }

  # serie completa: coeficientes
  if (!is.null(modelo_completa[[p]])) {
    bt = boot_reg(modelo_completa[[p]], B_boot, l_bloque)
    tablas_completa[[p]] = inferencia_boot(tablas_asint_completa[[p]], bt$Bb, bt$Bs, nivel_ic)
    tablas_completa[[p]]$esquema_boot = esquema_boot
  }
}

cf_boot_reg   = bind_rows(cf_boot)
proy_boot_reg = bind_rows(proy_boot) %>%
  mutate(dentro_ic = observado >= pred_li & observado <= pred_ls)

############################################################
######## SIGNIFICANCIA DE LOS EVENTOS (BOOTSTRAP-T) ########
############################################################

# una fila por principio, evento y modelo: razon exp(b) con IC y p-valor bootstrap-t (columnas
# principales), mas las columnas *_asint (Newey-West) y *_perc (percentil) como referencia
eventos_reg = bind_rows(resumen_eventos(tablas_base,     eventos_base,     "base"),
                        resumen_eventos(tablas_completa, eventos_completa, "completa"))

print(eventos_reg %>% select(modelo, evento, principio, cambio_pct, cambio_pct_li, cambio_pct_ls,
                             p_valor, signif, p_asint), digits = 3)

# sensibilidad de la inferencia al largo del bloque (solo coeficientes de los eventos)
combinaciones = expand.grid(esquema = esquemas_sens, l = l_sensibilidad, stringsAsFactors = FALSE)

sensibilidad_bloque_reg = bind_rows(lapply(seq_len(nrow(combinaciones)), function(k) {
  esq = combinaciones$esquema[k]; l = combinaciones$l[k]
  set.seed(semilla)
  bind_rows(lapply(lista_principio, function(p) {
    tb = list(); ev = list()
    bt = boot_reg(modelo_base[[p]], B_sens, l, esquema = esq)
    tb[[p]] = inferencia_boot(tablas_asint_base[[p]], bt$Bb, bt$Bs, nivel_ic)
    out = resumen_eventos(tb, eventos_base, "base")
    if (!is.null(modelo_completa[[p]])) {
      bt = boot_reg(modelo_completa[[p]], B_sens, l, esquema = esq)
      tb[[p]] = inferencia_boot(tablas_asint_completa[[p]], bt$Bb, bt$Bs, nivel_ic)
      out = bind_rows(out, resumen_eventos(tb, eventos_completa, "completa"))
    }
    out
  })) %>% mutate(esquema = esq, largo_bloque = l)
})) %>%
  select(esquema, largo_bloque, modelo, evento, principio, cambio_pct, cambio_pct_li, cambio_pct_ls, p_valor)

cat("\nSensibilidad al esquema y al ancho de ventana / bloque (p-valor bootstrap-t):\n")
print(tidyr::pivot_wider(sensibilidad_bloque_reg, id_cols = c(modelo, evento, principio),
                         names_from = c(esquema, largo_bloque), names_sep = "_l", values_from = p_valor),
      n = Inf, digits = 3)

write.csv(eventos_reg,             "salidas/regresion_eventos.csv",                 row.names = FALSE)
write.csv(sensibilidad_bloque_reg, "salidas/regresion_sensibilidad_bloque.csv",     row.names = FALSE)
write.csv(diagnostico_reg,         "salidas/regresion_diagnostico.csv",             row.names = FALSE)
write.csv(cf_boot_reg,             "salidas/regresion_contrafactual_bootstrap.csv", row.names = FALSE)
write.csv(proy_boot_reg,           "salidas/regresion_proyeccion_bootstrap.csv",    row.names = FALSE)

# un grafico por evento y por modelo (se guardan; no se muestran)
graficos_signif = list()
for (mod in c("base", "completa")) {
  evs = if (mod == "base") eventos_base else eventos_completa
  for (v in evs) {
    df = eventos_reg[eventos_reg$modelo == mod & eventos_reg$evento == v, ]
    if (all(is.na(df$razon))) next
    g = grafico_signif(df, titulos[[v]], etiqueta_modelo[[mod]],
                       eje_x = "Razon exp(b) con IC 95% bootstrap-t (escala log)", orden = lista_principio)
    graficos_signif[[paste(mod, v)]] = g
    guarda_gg(g, paste(titulos[[v]], "-", mod), dir_signif, ancho = 8,
              alto = 0.35 * length(lista_principio) + 2)
  }
}

############################################################
######################## GUARDADO ##########################
############################################################

parametros_reg = list(metodo = "Regresion segmentada (Newey-West)",
                      K_fourier = K_fourier, L_nw = L_nw, n_ajuste = n_ajuste, n_val = n_val,
                      T_rampa = T_rampa, nivel_ic = nivel_ic,
                      eventos_base = eventos_base, eventos_completa = eventos_completa,
                      T_pre_cf = T_pre_cf, B_boot = B_boot, esquema_boot = esquema_boot, l_bloque = l_bloque,
                      esquemas_sens = esquemas_sens, l_sensibilidad = l_sensibilidad, B_sens = B_sens,
                      semilla = semilla)

save(modelo_base, modelo_completa, datos_full, tablas_asint_base, tablas_asint_completa,
     tablas_base, tablas_completa, eventos_reg, sensibilidad_bloque_reg, diagnostico_reg,
     cf_boot_reg, proy_boot_reg, parametros_reg, lista_principio, file = archivo_modelos)

cat("Modelos guardados en", archivo_modelos, "\n")
