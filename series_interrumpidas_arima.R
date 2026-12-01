# series interrumpidas: ARIMA con intervencion

rm(list = ls())

library(dplyr)
library(forecast)
library(ggplot2)

#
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

dir_diagnostico = "graficos diagnostico ARIMA intervencion"
dir_signif      = "graficos significancia ARIMA intervencion"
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
dir.create(dir_diagnostico, showWarnings = FALSE)
dir.create(dir_signif,      showWarnings = FALSE)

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
  if (estacionalidad == "fourier") {
    auto.arima(y, xreg = xr, seasonal = FALSE, allowdrift = !incluir_tendencia,
               max.p = 2, max.q = 2, stepwise = FALSE, approximation = FALSE)
  } else {
    auto.arima(y, xreg = xr, seasonal = TRUE, D = 1, allowdrift = !incluir_tendencia,
               max.p = 2, max.q = 2, max.P = 1, max.Q = 1,
               stepwise = FALSE, approximation = FALSE)
  }
}

# ajusta, muestra/guarda el diagnostico e imprime las pruebas
ajusta_y_diagnostica = function(dat, desab, nombre, archivo) {

  xr  = xreg_modelo(dat, regresores(dat, desabastecimiento = desab))
  m   = ajusta_its(dat, xr)
  res = as.numeric(residuals(m))
  tit = paste(nombre, orden_arima(m))

  grafico_diagnostico(res, tit, ruta = file.path(dir_diagnostico, archivo),
                      ajustados = fitted(m), fitdf = sum(m$arma[1:4]))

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
############ SIGNIFICANCIA DE LOS EVENTOS ##################
############################################################

# tablas por principio (escala log): estimacion, error estandar, z, p-valor e IC
tablas_base     = lapply(modelo_base, tabla_arima, nivel = nivel_ic)
tablas_completa = lapply(Filter(Negate(is.null), modelo_completa), tabla_arima, nivel = nivel_ic)

# una fila por principio, evento y modelo (razon exp(b), cambio %, p-valor y estrellas)
eventos_its = bind_rows(resumen_eventos(tablas_base,     eventos_base,     "base"),
                        resumen_eventos(tablas_completa, eventos_completa, "completa"))

print(eventos_its %>% select(modelo, evento, principio, cambio_pct, cambio_pct_li, cambio_pct_ls,
                             p_valor, signif), digits = 3)

write.csv(eventos_its,     "salidas/its_arima_eventos.csv",     row.names = FALSE)
write.csv(info_its,        "salidas/its_arima_modelos.csv",     row.names = FALSE)
write.csv(diagnostico_its, "salidas/its_arima_diagnostico.csv", row.names = FALSE)

# un grafico por evento y por modelo (se guardan; no se muestran)
graficos_signif = list()
for (mod in c("base", "completa")) {
  evs = if (mod == "base") eventos_base else eventos_completa
  for (v in evs) {
    df = eventos_its[eventos_its$modelo == mod & eventos_its$evento == v, ]
    if (all(is.na(df$razon))) next
    g = grafico_signif(df, titulos[[v]], etiqueta_modelo[[mod]],
                       eje_x = "Razon exp(b) con IC 95% (ARIMA con intervencion, escala log)",
                       orden = lista_principio)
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
                      eventos_base = eventos_base, eventos_completa = eventos_completa)

save(modelo_base, modelo_completa, datos, xreg_base, xreg_base_proy, xreg_completa,
     tablas_base, tablas_completa, eventos_its, info_its, diagnostico_its, parametros_its,
     lista_principio, file = archivo_modelos)

cat("Modelos guardados en", archivo_modelos, "\n")
