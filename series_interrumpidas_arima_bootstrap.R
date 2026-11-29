# series interrumpidas: ARIMA con intervencion

rm(list = ls())

library(dplyr)
library(forecast)
library(ggplot2)

#
# v0.6: especificacion ampliada (p, q <= 3 y AR / MA estacional sin diferenciar junto a fourier); pruebas y
#       graficos diagnosticos sin los meses de inicializacion de las diferencias; wild bootstrap de las
#       innovaciones (cada innovacion queda en su mes: conserva la heterocedasticidad) con multiplicadores
#       Rademacher o Mammen, y wild dependiente en los modelos donde Ljung-Box(24) sigue rechazando; las
#       innovaciones futuras de la proyeccion se remuestrean de los residuales utiles
# v0.5: inferencia bootstrap-t de los coeficientes (simulacion del ARIMA con innovaciones remuestreadas y
#       reajuste con el orden fijo; en cada replica se usa el error estandar del reajuste); el pulso de
#       marzo de 2020 conserva la inferencia asintotica (depende de un solo mes); se reportan tambien los
#       IC y p-valores asintoticos y el IC percentil; proyeccion 2023-2025 del modelo base con intervalo de
#       prediccion bootstrap (parametros e innovaciones futuras), guardada en proy_boot_its; carpetas
#       graficos diagnosticos/intervencion y graficos significancia/intervencion
# v0.4: contrafactual del modelo base con IC de confianza bootstrap (simulacion del ARIMA con innovaciones
#       remuestreadas, reajuste con el orden fijo) desde marzo de 2020, guardado en cf_boot_its
# v0.3: el script solo muestra los graficos diagnosticos (R base, 6 paneles) con la bateria de pruebas;
#       significancia de cada evento de intervencion (pulso, fases de pandemia, rampa, desabastecimiento)
#       con un grafico por evento y por modelo (se guardan, no se muestran); pruebas agregadas: Ljung-Box
#       12 y 24, McLeod-Li, ARCH-LM, F de varianza por tercios, KPSS, ADF, media cero y raices AR/MA;
#       modelos, xreg y tablas en salidas/modelos_arima_intervencion.RData; los graficos de ajuste,
#       contrafactual y proyeccion pasan a comparacion_predicciones.R; "validacion" pasa a llamarse
#       "serie completa"
# v0.2: graficos para tesis y graficos diagnosticos guardados; tendencia lineal en el modelo
# v0.1: ARIMA con intervencion (pulso, bloque, escalon y rampa) con errores ARMA via auto.arima

# directorio del script en RStudio (desde Rscript se usa el directorio actual)
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
source("funciones_comunes.R")

load("Lista Principios DHD.RData")

lista_principio = names(principio)

############################################################
######################## PARAMETROS ########################
############################################################

K_fourier = 3     # armonicos de fourier para la estacionalidad anual (2K parametros; K <= 6)
n_base    = 72    # modelo base: enero de 2017 a diciembre de 2022
n_val     = 108   # serie completa: hasta diciembre de 2025 (incluye desabastecimiento)
n_min_completa = 84  # la serie completa necesita datos al menos hasta diciembre de 2023
T_pulso   = 39    # marzo de 2020 (acaparamiento); NULL elimina el pulso
T_rampa   = 45    # igual que regresion_NW.R: pmax(indice - 45, 0), positiva desde octubre de 2020
nivel_ic  = 0.95
estacionalidad    = "fourier"  # "fourier" (xreg + errores ARMA) o "sarima" (D = 1)
incluir_tendencia = TRUE       # tendencia lineal como en regresion_NW.R
max_pq            = 3          # orden maximo de p y q en auto.arima
arma_estacional   = TRUE       # con fourier: permite AR / MA estacional (P, Q <= 1) sin diferenciar (D = 0)

# bootstrap (coeficientes, contrafactual y proyeccion salen de las mismas replicas)
T_pre_cf  = 38    # el contrafactual se reporta desde el mes siguiente (marzo de 2020), como en auto.arima
B_boot    = 1999  # replicas bootstrap (cada una reajusta un Arima con el orden fijo); p-valor minimo ~ 0.001
semilla   = 2026
n_nucleos = nucleos_disponibles()  # nucleos en paralelo (todos menos uno; 1 = secuencial)
esquema_boot  = "wild"        # "wild" (heterocedasticidad) o "iid" (remuestreo independiente de innovaciones)
multiplicador = "rademacher"  # "rademacher" o "mammen" (residuales asimetricos)
p_lb_dep      = 0.05          # si Ljung-Box(24) de los residuales < p_lb_dep se usa wild dependiente
l_wild_dep    = NULL          # ancho de la ventana del wild dependiente; NULL usa n^(1/3)

dir_diagnostico = "graficos diagnosticos/intervencion"
dir_signif      = "graficos significancia/intervencion"
archivo_modelos = "salidas/modelos_arima_intervencion.RData"
formatos        = c("png")  # c("png", "pdf") guarda tambien vectorial para LaTeX
dpi_fig         = 300

eventos_base     = c("pulso_marzo", "pandemia1", "pandemia2", "rampa")
if (is.null(T_pulso)) eventos_base = setdiff(eventos_base, "pulso_marzo")
eventos_completa = c(eventos_base, "desabastecimiento")

titulos = c(pulso_marzo       = "Pulso marzo de 2020 (acaparamiento)",
            pandemia1         = "Pandemia (fase 1)",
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

# regresores de intervencion
#   pulso_marzo       : pulso en T_pulso
#   pandemia1         : bloque transitorio (abril a septiembre de 2020 segun la base)
#   pandemia2         : escalon desde octubre de 2020
#   rampa             : cambio de pendiente desde T_rampa
#   desabastecimiento : bloque (marzo a noviembre de 2023), solo en la serie completa
regresores = function(dat, desabastecimiento = FALSE) {

  X = cbind(pandemia1 = as.numeric(dat$pandemia1),
            pandemia2 = as.numeric(dat$pandemia2),
            rampa     = pmax(dat$indice - T_rampa, 0))

  if (!is.null(T_pulso)) X = cbind(pulso_marzo = as.numeric(dat$indice == T_pulso), X)
  if (desabastecimiento) X = cbind(X, desabastecimiento = as.numeric(dat$desabastecimiento))

  X
}

# matriz xreg completa del modelo: intervenciones, tendencia y estacionalidad
xreg_modelo = function(dat, X) {

  out = X
  if (incluir_tendencia)           out = cbind(out, tendencia = dat$indice)
  if (estacionalidad == "fourier") out = cbind(out, terminos_fourier(dat$indice, K_fourier))

  out
}

# log(DHDt) con errores ARMA y regresores de intervencion
ajusta_its = function(dat, xr) {

  y = ts(log(dat$DHDt), start = c(2017, 1), frequency = 12)

  # con tendencia en xreg la deriva de auto.arima seria redundante
  # con fourier la estacionalidad determinista va en xreg; el AR / MA estacional (D = 0) recoge la
  # estacionalidad estocastica que los terminos de fourier no capturan
  if (estacionalidad == "fourier") {
    auto.arima(y, xreg = xr, seasonal = arma_estacional, D = 0, allowdrift = !incluir_tendencia,
               max.p = max_pq, max.q = max_pq, max.P = 1, max.Q = 1,
               stepwise = FALSE, approximation = FALSE)
  } else {
    auto.arima(y, xreg = xr, seasonal = TRUE, D = 1, allowdrift = !incluir_tendencia,
               max.p = max_pq, max.q = max_pq, max.P = 1, max.Q = 1,
               stepwise = FALSE, approximation = FALSE)
  }
}

# ajusta, muestra/guarda el diagnostico e imprime las pruebas
ajusta_y_diagnostica = function(dat, desab, nombre, archivo) {

  xr  = xreg_modelo(dat, regresores(dat, desabastecimiento = desab))
  m   = ajusta_its(dat, xr)
  res = residuales_arima(m)   # sin los meses de inicializacion de las diferencias
  tit = paste(nombre, orden_arima(m))

  grafico_diagnostico(res, tit, ruta = file.path(dir_diagnostico, archivo),
                      ajustados = ajustados_arima(m), fitdf = sum(m$arma[1:4]))

  pr = pruebas_arima(m)
  imprime_pruebas(pr, tit, res)

  list(modelo = m, xreg = xr, pruebas = pr)
}

############################################################
######################## MODELAMIENTO ######################
############################################################

modelo_base     = vector("list", length(lista_principio))
modelo_completa = vector("list", length(lista_principio))
datos           = vector("list", length(lista_principio))
xreg_base       = vector("list", length(lista_principio))  # xreg del ajuste base (1:n_base)
xreg_base_proy  = vector("list", length(lista_principio))  # xreg de la proyeccion base (n_base+1:n_val)
xreg_completa   = vector("list", length(lista_principio))  # xreg de la serie completa
diagnostico     = list()

for (i in 1:length(lista_principio)) {

  p = lista_principio[i]
  cat(i, ":", p, "...\n")

  dat = as.data.frame(principio[[i]])
  dat = dat[order(dat$indice), ]
  dat$fecha = as.Date(dat$fecha)
  stopifnot(nrow(dat) >= n_base)
  datos[[i]] = dat

  # modelo base: sin desabastecimiento (queda fuera de la ventana)
  aj = ajusta_y_diagnostica(dat[1:n_base, ], FALSE, paste(p, "- base"),
                            paste0(nombre_archivo(p), " - base.png"))
  modelo_base[[i]] = aj$modelo
  xreg_base[[i]]   = aj$xreg
  diagnostico[[length(diagnostico) + 1]] = cbind(principio = p, modelo = "base", aj$pruebas)

  # regresores de la proyeccion del modelo base sobre 2023-2025 (sin desabastecimiento)
  if (nrow(dat) > n_base) {
    dat_n = dat[(n_base + 1):min(n_val, nrow(dat)), ]
    xreg_base_proy[[i]] = xreg_modelo(dat_n, regresores(dat_n))
  }

  # serie completa con indicadora de desabastecimiento
  if (nrow(dat) >= n_min_completa) {
    aj = ajusta_y_diagnostica(dat[1:min(n_val, nrow(dat)), ], TRUE, paste(p, "- serie completa"),
                              paste0(nombre_archivo(p), " - completa.png"))
    modelo_completa[[i]] = aj$modelo
    xreg_completa[[i]]   = aj$xreg
    diagnostico[[length(diagnostico) + 1]] = cbind(principio = p, modelo = "completa", aj$pruebas)
  } else {
    cat("Sin datos hasta el indice", n_min_completa, ": se omite la serie completa de", p, "\n")
  }
}

names(modelo_base) = names(modelo_completa) = names(datos) = lista_principio
names(xreg_base)   = names(xreg_base_proy)  = names(xreg_completa) = lista_principio
diagnostico_its = bind_rows(diagnostico)

info_its = bind_rows(lapply(lista_principio, function(p) {
  bind_rows(
    data.frame(principio = p, modelo = "base", orden = orden_arima(modelo_base[[p]]),
               aicc = modelo_base[[p]]$aicc),
    if (!is.null(modelo_completa[[p]]))
      data.frame(principio = p, modelo = "completa", orden = orden_arima(modelo_completa[[p]]),
                 aicc = modelo_completa[[p]]$aicc))
}))
print(info_its)

############################################################
######################## BOOTSTRAP #########################
############################################################

# bootstrap basado en el modelo (innovaciones remuestreadas, orden fijo):
#   y* simulada del ARIMA ajustado -> reajuste -> b* y se* (error estandar del reajuste)
#   parametros de la replica aplicados a la serie observada:
#     contrafactual* = ajustado* - X_ev b*                     (ventana de ajuste, desde marzo de 2020)
#     proyeccion*    = trayectoria simulada hacia adelante con innovaciones remuestreadas (2023-2025)
boot_its = function(m, dat, xr, B, esquema, xr_proy = NULL, con_cf = FALSE) {

  y   = ts(log(dat$DHDt), start = c(2017, 1), frequency = 12)
  b   = coef(m); k = length(b)
  ev  = intersect(eventos_completa, colnames(xr))
  idx = if (con_cf) which(dat$indice > T_pre_cf) else integer(0)
  nc  = length(idx)
  np  = if (is.null(xr_proy)) 0 else nrow(xr_proy)
  cf  = function(fo) as.numeric(fitted(fo))[idx] - as.numeric(xr[idx, ev, drop = FALSE] %*% coef(fo)[ev])

  M = replica_boot(B, function(r) {
    rb = reajuste_boot_arima(m, y, xr, esquema, multiplicador, l_wild_dep)
    if (is.null(rb)) return(rep(NA_real_, 2 * k + nc + np))
    se = suppressWarnings(sqrt(diag(rb$fit$var.coef)))
    c(coef(rb$fit)[names(b)], se[names(b)],
      if (nc > 0) cf(rb$fo),
      if (np > 0) as.numeric(simulate(rb$fo, nsim = np, future = TRUE, xreg = xr_proy,
                                      innov = innovaciones_futuras(rb$fo, np))))
  }, n_nucleos)

  Bb = M[1:k, , drop = FALSE];             rownames(Bb) = names(b)
  Bs = M[(k + 1):(2 * k), , drop = FALSE]; rownames(Bs) = names(b)

  list(Bb = Bb, Bs = Bs, idx = idx,
       Mcf = if (nc > 0) M[2 * k + 1:nc, , drop = FALSE],
       Mp  = if (np > 0) M[2 * k + nc + 1:np, , drop = FALSE],
       cf_punto = if (nc > 0) exp(cf(m)),
       p_punto  = if (np > 0) exp(as.numeric(forecast(m, h = np, xreg = xr_proy)$mean)))
}

# inferencia asintotica (referencia)
tablas_asint_base     = lapply(modelo_base, tabla_arima, nivel = nivel_ic)
tablas_asint_completa = lapply(Filter(Negate(is.null), modelo_completa), tabla_arima, nivel = nivel_ic)

# el pulso depende de un solo mes: su inferencia principal queda asintotica
usar_asint = if (is.null(T_pulso)) character(0) else "pulso_marzo"
nombre_asint = "asintotico"

tablas_base = list(); tablas_completa = list()
cf_boot = list(); proy_boot = list(); esquemas = list()

# esquema de cada modelo: wild (o iid) salvo que quede autocorrelacion (Ljung-Box(24) < p_lb_dep), en cuyo
# caso los multiplicadores pasan a ser dependientes para conservarla
elige_esquema = function(m) {
  if (esquema_boot != "wild") return(esquema_boot)
  lb = Box.test(residuales_arima(m), lag = 24, type = "Ljung-Box", fitdf = sum(m$arma[1:4]))$p.value
  if (lb < p_lb_dep) "wild_dep" else "wild"
}

set.seed(semilla)
for (p in lista_principio) {

  cat("Bootstrap:", p, "...\n")
  dat = datos[[p]]

  # modelo base: coeficientes, contrafactual y proyeccion 2023-2025 (sin desabastecimiento)
  xp = xreg_base_proy[[p]]
  esq = elige_esquema(modelo_base[[p]])
  bt  = boot_its(modelo_base[[p]], dat[1:n_base, ], xreg_base[[p]], B_boot, esq, xp, con_cf = TRUE)
  ok = sum(colSums(is.na(bt$Bb)) == 0)
  if (ok < 0.9 * B_boot) cat("  Aviso: solo", ok, "replicas validas de", B_boot, "\n")

  tablas_base[[p]] = inferencia_boot(tablas_asint_base[[p]], bt$Bb, bt$Bs, nivel_ic, usar_asint, nombre_asint)
  tablas_base[[p]]$esquema_boot = esq
  esquemas[[length(esquemas) + 1]] = data.frame(principio = p, modelo = "base", esquema_boot = esq)
  cf_boot[[p]] = tabla_cf_boot(p, dat[bt$idx, ], bt$cf_punto, resumen_boot(bt$Mcf, nivel_ic),
                               "ARIMA con intervencion")

  if (!is.null(xp)) {
    dp = dat[n_base + 1:nrow(xp), ]
    pc = percentiles_exp(bt$Mp, nivel_ic)
    proy_boot[[p]] = data.frame(principio = p, metodo = "ARIMA con intervencion",
                                indice = dp$indice, fecha = dp$fecha, observado = dp$DHDt,
                                prediccion = bt$p_punto, pred_li = pc$li, pred_ls = pc$ls,
                                n_boot = pc$n_ok)
  }

  # serie completa: coeficientes
  if (!is.null(modelo_completa[[p]])) {
    dc = dat[1:nrow(xreg_completa[[p]]), ]
    esq = elige_esquema(modelo_completa[[p]])
    bt  = boot_its(modelo_completa[[p]], dc, xreg_completa[[p]], B_boot, esq)
    tablas_completa[[p]] = inferencia_boot(tablas_asint_completa[[p]], bt$Bb, bt$Bs, nivel_ic,
                                           usar_asint, nombre_asint)
    tablas_completa[[p]]$esquema_boot = esq
    esquemas[[length(esquemas) + 1]] = data.frame(principio = p, modelo = "completa", esquema_boot = esq)
  }
}

cf_boot_its   = bind_rows(cf_boot)
info_its      = left_join(info_its, bind_rows(esquemas), by = c("principio", "modelo"))
print(info_its)
proy_boot_its = bind_rows(proy_boot) %>%
  mutate(dentro_ic = observado >= pred_li & observado <= pred_ls)

############################################################
######## SIGNIFICANCIA DE LOS EVENTOS (BOOTSTRAP-T) ########
############################################################

# una fila por principio, evento y modelo: razon exp(b) con IC y p-valor bootstrap-t (columnas
# principales; asintoticas en el pulso), mas *_asint y *_perc como referencia
eventos_its = bind_rows(resumen_eventos(tablas_base,     eventos_base,     "base"),
                        resumen_eventos(tablas_completa, eventos_completa, "completa"))

print(eventos_its %>% select(modelo, evento, principio, cambio_pct, cambio_pct_li, cambio_pct_ls,
                             p_valor, signif, p_asint, metodo_ic), digits = 3)

write.csv(eventos_its,     "salidas/its_arima_eventos.csv",                  row.names = FALSE)
write.csv(info_its,        "salidas/its_arima_modelos.csv",                  row.names = FALSE)
write.csv(diagnostico_its, "salidas/its_arima_diagnostico.csv",              row.names = FALSE)
write.csv(cf_boot_its,     "salidas/its_arima_contrafactual_bootstrap.csv",  row.names = FALSE)
write.csv(proy_boot_its,   "salidas/its_arima_proyeccion_bootstrap.csv",     row.names = FALSE)

# un grafico por evento y por modelo (se guardan; no se muestran)
graficos_signif = list()
for (mod in c("base", "completa")) {
  evs = if (mod == "base") eventos_base else eventos_completa
  for (v in evs) {
    df = eventos_its[eventos_its$modelo == mod & eventos_its$evento == v, ]
    if (all(is.na(df$razon))) next
    eje = if (v %in% usar_asint) "Razon exp(b) con IC 95% asintotico (escala log)"
          else "Razon exp(b) con IC 95% bootstrap-t (escala log)"
    g = grafico_signif(df, titulos[[v]], etiqueta_modelo[[mod]], eje_x = eje, orden = lista_principio)
    graficos_signif[[paste(mod, v)]] = g
    guarda_gg(g, paste(titulos[[v]], "-", mod), dir_signif, ancho = 8,
              alto = 0.35 * length(lista_principio) + 2)
  }
}

############################################################
######################## GUARDADO ##########################
############################################################

parametros_its = list(metodo = "ARIMA con intervencion",
                      K_fourier = K_fourier, n_base = n_base, n_val = n_val, T_pulso = T_pulso,
                      T_rampa = T_rampa, nivel_ic = nivel_ic, estacionalidad = estacionalidad,
                      incluir_tendencia = incluir_tendencia,
                      eventos_base = eventos_base, eventos_completa = eventos_completa,
                      T_pre_cf = T_pre_cf, B_boot = B_boot, semilla = semilla,
                      max_pq = max_pq, arma_estacional = arma_estacional, esquema_boot = esquema_boot,
                      multiplicador = multiplicador, p_lb_dep = p_lb_dep, l_wild_dep = l_wild_dep)

save(modelo_base, modelo_completa, datos, xreg_base, xreg_base_proy, xreg_completa,
     tablas_asint_base, tablas_asint_completa, tablas_base, tablas_completa, eventos_its, info_its,
     diagnostico_its, cf_boot_its, proy_boot_its, parametros_its, lista_principio, file = archivo_modelos)

cat("Modelos guardados en", archivo_modelos, "\n")
