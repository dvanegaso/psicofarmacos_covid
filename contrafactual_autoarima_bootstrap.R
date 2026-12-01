# contrafactual con auto.arima

rm(list = ls())

library(dplyr)
library(forecast)
library(ggplot2)

#
# v0.6: pruebas y graficos diagnosticos sin los meses de inicializacion de las diferencias (los 12 primeros
#       residuales de un SARIMA con D = 1 son casi cero y falseaban normalidad y la F por tercios); el
#       bootstrap remuestrea solo residuales utiles (antes entraban esos 12 casi nulos y el IC salia estrecho)
# v0.5: nombres de los principios desde la lista cargada; B = 1999; carpetas graficos diagnosticos/contrafactual
#       y graficos significancia/contrafactual
# v0.4: IC de confianza bootstrap del contrafactual (simulacion del modelo con innovaciones remuestreadas,
#       reajuste con el orden fijo); el efecto observado / contrafactual y su p-valor salen del bootstrap;
#       el intervalo de prediccion del pronostico queda como referencia (pred_li, pred_ls)
# v0.3: el script solo muestra los graficos diagnosticos (R base, 6 paneles) con la bateria de pruebas
#       (Ljung-Box 12 y 24, McLeod-Li, ARCH-LM, F de varianza por tercios, KPSS, ADF, media cero y
#       raices AR/MA); p-valor del efecto observado frente al contrafactual a 6, 12 y 24 meses con un
#       grafico por horizonte (se guardan, no se muestran); modelos y tablas en
#       salidas/modelos_contrafactual_autoarima.RData; los graficos observado vs contrafactual pasan a
#       comparacion_predicciones.R
# v0.2: graficos para tesis y graficos diagnosticos guardados
# v0.1: contrafactual con auto.arima (candidatos Fourier y SARIMA), validacion por origen movil,
#       resumen del efecto a 6, 12 y 24 meses desde T1

# directorio del script en RStudio (desde Rscript se usa el directorio actual)
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
source("funciones_comunes.R")

load("Lista Principios DHD.RData")

lista_principio = names(principio)

############################################################
######################## PARAMETROS ########################
############################################################

T_pre      = 38   # ultimo mes del ajuste (febrero de 2020, indice 1 = enero de 2017); marzo de 2020 queda fuera
T1         = 40   # primer mes completo de aislamiento obligatorio (abril de 2020)
T_fin      = 72   # ultimo mes del contrafactual (diciembre de 2022); hasta 108 si se amplia
K_fourier  = 3    # armonicos de fourier para la estacionalidad anual (2K parametros; K <= 6)
h_reporte  = c(6, 12, 24)  # meses desde T1; T1 cuenta como mes 1
origen_min = 24   # primer origen de la validacion por origen movil
h_val      = 6    # horizonte (meses) de cada pronostico en la validacion
nivel_ic   = 0.95
candidatos = c("fourier", "sarima")  # fourier: xreg + errores ARMA; sarima: D = 1

# bootstrap del contrafactual (IC de confianza: solo incertidumbre de los parametros)
B_boot    = 1999  # replicas bootstrap (cada una reajusta un Arima con el orden fijo); p-valor minimo 2/(B+1)
semilla   = 2026
n_nucleos = nucleos_disponibles()  # nucleos en paralelo (todos menos uno; 1 = secuencial)

dir_diagnostico = "graficos diagnosticos/contrafactual"
dir_signif      = "graficos significancia/contrafactual"
archivo_modelos = "salidas/modelos_contrafactual_autoarima.RData"
formatos        = c("png")  # c("png", "pdf") guarda tambien vectorial para LaTeX
dpi_fig         = 300

dir.create("salidas",       showWarnings = FALSE)
dir.create(dir_diagnostico, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_signif,      showWarnings = FALSE, recursive = TRUE)

############################################################
######################## FUNCIONES #########################
############################################################

# serie mensual en escala log desde enero de 2017
serie_log = function(x) ts(as.numeric(x), start = c(2017, 1), frequency = 12)

# ajusta un candidato a la serie previa y (en escala log)
ajusta_candidato = function(y, indice, tipo) {

  if (tipo == "fourier") {
    auto.arima(y, xreg = terminos_fourier(indice, K_fourier), seasonal = FALSE,
               max.p = 2, max.q = 2, stepwise = FALSE, approximation = FALSE)
  } else {
    auto.arima(y, seasonal = TRUE, D = 1,
               max.p = 2, max.q = 2, max.P = 1, max.Q = 1,
               stepwise = FALSE, approximation = FALSE)
  }
}

# pronostico del candidato para los meses indice_nuevo
pronostica_candidato = function(modelo, tipo, indice_nuevo, nivel) {

  if (tipo == "fourier") {
    forecast(modelo, h = length(indice_nuevo), level = 100 * nivel,
             xreg = terminos_fourier(indice_nuevo, K_fourier))
  } else {
    forecast(modelo, h = length(indice_nuevo), level = 100 * nivel)
  }
}

# validacion por origen movil: ajusta con 1:o, pronostica h meses y mide el error en escala log
valida_candidato = function(y, tipo, origenes, h) {

  errores = lapply(origenes, function(o) {
    y_o = serie_log(y[1:o])
    m   = tryCatch(ajusta_candidato(y_o, 1:o, tipo), error = function(e) NULL)
    if (is.null(m)) return(rep(NA_real_, h))
    f = pronostica_candidato(m, tipo, (o + 1):(o + h), nivel_ic)
    as.numeric(y[(o + 1):(o + h)]) - as.numeric(f$mean)
  })

  E = do.call(rbind, errores)
  c(RMSE = sqrt(mean(E^2, na.rm = TRUE)), MAE = mean(abs(E), na.rm = TRUE))
}

############################################################
######################## MODELAMIENTO ######################
############################################################

modelo_cf   = vector("list", length(lista_principio))
candidato   = setNames(character(length(lista_principio)), lista_principio)
contrafact  = vector("list", length(lista_principio))
validacion  = vector("list", length(lista_principio))
resumen_h   = vector("list", length(lista_principio))
info_modelo = vector("list", length(lista_principio))
datos       = vector("list", length(lista_principio))
diagnostico = vector("list", length(lista_principio))

set.seed(semilla)

for (i in 1:length(lista_principio)) {

  p = lista_principio[i]
  cat(i, ":", p, "...\n")

  dat = as.data.frame(principio[[i]])
  dat = dat[order(dat$indice), ]
  dat$fecha = as.Date(dat$fecha)
  stopifnot(nrow(dat) >= T_fin)
  datos[[i]] = dat   # se guarda completa; el contrafactual usa 1:T_fin

  y_pre = serie_log(log(dat$DHDt[1:T_pre]))

  # validacion por origen movil dentro del periodo previo
  origenes = origen_min:(T_pre - h_val)
  val   = sapply(candidatos, function(tp) valida_candidato(y_pre, tp, origenes, h_val))
  mejor = candidatos[which.min(val["RMSE", ])]
  candidato[i] = mejor

  validacion[[i]] = data.frame(principio = p, candidato = candidatos, t(val),
                               elegido = candidatos == mejor, row.names = NULL)

  # ajuste final del candidato elegido con todo el periodo previo
  m   = ajusta_candidato(y_pre, 1:T_pre, mejor)
  res = residuales_arima(m)   # sin los meses de inicializacion de las diferencias (12 en un SARIMA con D = 1)
  tit = paste(p, "-", mejor, orden_arima(m))

  cat("Validacion por origen movil (escala log):\n")
  print(round(val, 4))

  grafico_diagnostico(res, tit, ruta = file.path(dir_diagnostico, paste0(nombre_archivo(p), ".png")),
                      ajustados = ajustados_arima(m), fitdf = sum(m$arma[1:4]))

  pr = pruebas_arima(m)
  imprime_pruebas(pr, tit, res)
  diagnostico[[i]] = cbind(principio = p, modelo = mejor, pr)

  # contrafactual: pronostico del modelo previo sobre los meses posteriores
  idx_f = (T_pre + 1):T_fin
  f     = pronostica_candidato(m, mejor, idx_f, nivel_ic)

  # IC de confianza bootstrap del contrafactual (solo incertidumbre de los parametros):
  #   y* simulada del modelo con innovaciones remuestreadas -> reajuste con el orden fijo ->
  #   parametros aplicados a la serie previa observada -> pronostico medio sobre idx_f
  # exp() de la media en log es una mediana, no una media; la diferencia es pequena
  xr_pre = if (mejor == "fourier") terminos_fourier(1:T_pre, K_fourier) else NULL
  xr_f   = if (mejor == "fourier") terminos_fourier(idx_f, K_fourier) else NULL
  M = replica_boot(B_boot, function(r) {
    rb = reajuste_boot_arima(m, y_pre, xr_pre)
    if (is.null(rb)) return(rep(NA_real_, length(idx_f)))
    as.numeric(forecast(rb$fo, h = length(idx_f), xreg = xr_f)$mean)
  }, n_nucleos)
  rb = resumen_boot(M, nivel_ic)
  if (rb$n_ok < 0.9 * B_boot) cat("  Aviso: solo", rb$n_ok, "replicas validas de", B_boot, "\n")

  # efecto observado / contrafactual con IC y p-valor bootstrap (el observado se toma como fijo)
  cf = tabla_cf_boot(p, dat[idx_f, ], exp(as.numeric(f$mean)), rb, "Contrafactual auto.arima")
  cf$efecto    = cf$observado - cf$contrafactual
  cf$efecto_li = cf$observado - cf$cf_ls
  cf$efecto_ls = cf$observado - cf$cf_li

  # intervalo de prediccion del pronostico (incluye el ruido mensual), solo como referencia
  cf$pred_li = exp(as.numeric(f$lower[, 1]))
  cf$pred_ls = exp(as.numeric(f$upper[, 1]))

  contrafact[[i]] = cf

  # efecto a h meses desde T1 (T1 cuenta como mes 1)
  resumen_h[[i]] = cbind(meses_desde_T1 = h_reporte, cf[match(T1 + h_reporte - 1, cf$indice), ])

  lb = Box.test(res, lag = 12, type = "Ljung-Box", fitdf = sum(m$arma[1:4]))
  info_modelo[[i]] = data.frame(principio = p, candidato = mejor, orden = orden_arima(m),
                                aicc = m$aicc, rmse_val = min(val["RMSE", ]), lb_p = lb$p.value)

  modelo_cf[[i]] = m
}

names(modelo_cf) = names(contrafact) = names(validacion) = names(resumen_h) = lista_principio
names(info_modelo) = names(datos) = names(diagnostico) = lista_principio

############################################################
######################## RESUMENES #########################
############################################################

validacion_df  = bind_rows(validacion)
contrafact_df  = bind_rows(contrafact)
resumen_h_df   = bind_rows(resumen_h)
info_modelo_df = bind_rows(info_modelo)
diagnostico_cf = bind_rows(diagnostico)

print(info_modelo_df)
print(resumen_h_df %>% select(principio, meses_desde_T1, cambio_pct, cambio_pct_li, cambio_pct_ls,
                              p_valor, signif), digits = 3)

write.csv(validacion_df,  "salidas/contrafactual_validacion.csv",  row.names = FALSE)
write.csv(contrafact_df,  "salidas/contrafactual_series.csv",      row.names = FALSE)
write.csv(resumen_h_df,   "salidas/contrafactual_resumen_h.csv",   row.names = FALSE)
write.csv(info_modelo_df, "salidas/contrafactual_modelos.csv",     row.names = FALSE)
write.csv(diagnostico_cf, "salidas/contrafactual_diagnostico.csv", row.names = FALSE)

meses_es = c("enero", "febrero", "marzo", "abril", "mayo", "junio", "julio", "agosto",
             "septiembre", "octubre", "noviembre", "diciembre")

# un grafico por horizonte: razon observado / contrafactual con su p-valor (se guardan; no se muestran)
graficos_signif = list()
for (h in h_reporte) {
  df = resumen_h_df[resumen_h_df$meses_desde_T1 == h, ]
  df$signif        = estrellas(df$p_valor)
  df$significativo = factor(ifelse(!is.na(df$p_valor) & df$p_valor < 0.05, "Si", "No"),
                            levels = c("No", "Si"))
  df$li = df$razon_li; df$ls = df$razon_ls
  g = grafico_signif(df, paste("Efecto a", h, "meses desde T1"),
                     paste0("Observado frente al contrafactual auto.arima (", meses_es[as.integer(format(df$fecha[1], "%m"))],
                            " de ", format(df$fecha[1], "%Y"), "; IC y p-valor bootstrap)"),
                     eje_x = "Razon observado / contrafactual con IC 95% bootstrap (escala log)",
                     orden = lista_principio)
  graficos_signif[[paste(h)]] = g
  guarda_gg(g, paste("efecto a", h, "meses"), dir_signif, ancho = 8,
            alto = 0.35 * length(lista_principio) + 2)
}

############################################################
######################## GUARDADO ##########################
############################################################

parametros_cf = list(metodo = "Contrafactual auto.arima",
                     T_pre = T_pre, T1 = T1, T_fin = T_fin, K_fourier = K_fourier,
                     h_reporte = h_reporte, nivel_ic = nivel_ic, candidatos = candidatos,
                     B_boot = B_boot, semilla = semilla)

save(modelo_cf, candidato, datos, validacion_df, contrafact_df, resumen_h_df, info_modelo_df,
     diagnostico_cf, parametros_cf, lista_principio, file = archivo_modelos)

cat("Modelos guardados en", archivo_modelos, "\n")
