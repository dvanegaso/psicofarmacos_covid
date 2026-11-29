# comparacion grafica de las predicciones de los tres modelamientos de la media:
#   regresion segmentada con errores Newey-West   (salidas/modelos_regresion_NW.RData)
#   ARIMA con intervencion                         (salidas/modelos_arima_intervencion.RData)
#   contrafactual auto.arima                       (salidas/modelos_contrafactual_autoarima.RData)
# no se reajusta ningun modelo: todo sale de los objetos guardados

rm(list = ls())

library(dplyr)
library(forecast)
library(sandwich)
library(ggplot2)

#
# v0.1: contrafactual sin intervencion de los tres metodos (marzo de 2020 a diciembre de 2022),
#       prediccion de cada modelo con ajuste y pronostico hasta diciembre de 2025, diferencia porcentual
#       observado / contrafactual y precision de la proyeccion 2023-2025

# directorio del script en RStudio (desde Rscript se usa el directorio actual)
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
source("funciones_comunes.R")

############################################################
######################## PARAMETROS ########################
############################################################

archivo_reg = "salidas/modelos_regresion_NW.RData"
archivo_its = "salidas/modelos_arima_intervencion.RData"
archivo_cf  = "salidas/modelos_contrafactual_autoarima.RData"

n_fin      = 108   # ultimo mes de la prediccion (diciembre de 2025)
T_fin_comp = 72    # ultimo mes del contrafactual comun (diciembre de 2022, fin del ajuste base)
nivel_ic   = 0.95

dir_graficos = "graficos comparacion predicciones"
formatos     = c("png")  # c("png", "pdf") guarda tambien vectorial para LaTeX
dpi_fig      = 300

dir.create("salidas",    showWarnings = FALSE)
dir.create(dir_graficos, showWarnings = FALSE)

############################################################
######################## CARGA #############################
############################################################

# cada archivo en su propio entorno (los tres usan nombres como modelo_base o datos)
reg = new.env(); load(archivo_reg, envir = reg)
its = new.env(); load(archivo_its, envir = its)
cfa = new.env(); load(archivo_cf,  envir = cfa)

lista_principio = Reduce(intersect, list(reg$lista_principio, its$lista_principio, cfa$lista_principio))

# nombres de los metodos (desde los parametros guardados) y colores
met_reg = reg$parametros_reg$metodo
met_its = its$parametros_its$metodo
met_cf  = cfa$parametros_cf$metodo
metodos = c(met_reg, met_its, met_cf)

colores_metodo = setNames(c("#1B9E77", "#D95F02", "#7570B3"), metodos)
colores_linea  = c("Observado" = "black", colores_metodo)

n_ajuste = reg$parametros_reg$n_ajuste   # fin del ajuste de la regresion base
n_base   = its$parametros_its$n_base     # fin del ajuste del ARIMA base
T_pre    = cfa$parametros_cf$T_pre       # fin del ajuste del contrafactual auto.arima

############################################################
######################## PREDICCIONES ######################
############################################################

# esquema comun: una fila por mes con
#   prediccion, pred_li, pred_ls : prediccion del modelo (ajuste dentro de la ventana, pronostico fuera;
#                                  el intervalo solo se reporta fuera de la ventana de ajuste)
#   contrafactual, cf_li, cf_ls  : prediccion sin intervenciones desde el mes siguiente a T_pre

# regresion: X b (intervalo de prediccion con varianza NW de X b mas sigma^2) y X0 b sin intervenciones
pred_regresion = function(m, d, nivel) {

  n   = nrow(d)
  X   = model.matrix(delete.response(terms(m)), data = d)
  b   = coef(m)
  V   = vcov_nw(m, reg$parametros_reg$L_nw)
  q   = qt(1 - (1 - nivel) / 2, df.residual(m))
  X0  = X
  X0[, intersect(colnames(X), reg$parametros_reg$eventos_completa)] = 0

  eta   = as.numeric(X  %*% b)
  eta0  = as.numeric(X0 %*% b)
  se_pr = sqrt(pmax(rowSums((X  %*% V) * X),  0) + sigma(m)^2)
  se_cf = sqrt(pmax(rowSums((X0 %*% V) * X0), 0))
  fuera = d$indice > nobs(m)
  en_cf = d$indice > T_pre

  data.frame(indice = d$indice, fecha = d$fecha, metodo = met_reg,
             segmento      = ifelse(fuera, "Pronostico", "Ajuste"),
             prediccion    = exp(eta),
             pred_li       = ifelse(fuera, exp(eta - q * se_pr), NA),
             pred_ls       = ifelse(fuera, exp(eta + q * se_pr), NA),
             contrafactual = ifelse(en_cf, exp(eta0), NA),
             cf_li         = ifelse(en_cf, exp(eta0 - q * se_cf), NA),
             cf_ls         = ifelse(en_cf, exp(eta0 + q * se_cf), NA))
}

# ARIMA con intervencion: ajuste en 1:n_base y pronostico con xreg de la proyeccion (sin desabastecimiento);
# contrafactual = ajuste dividido por el efecto de las intervenciones (solo varianza de los coeficientes)
pred_its = function(m, xr, xr_proy, d, nivel) {

  z  = qnorm(1 - (1 - nivel) / 2)
  nm = intersect(its$parametros_its$eventos_completa, names(coef(m)))
  V  = m$var.coef[nm, nm, drop = FALSE]
  Xm = xr[, nm, drop = FALSE]
  xb = as.numeric(Xm %*% coef(m)[nm])
  se = sqrt(pmax(rowSums((Xm %*% V) * Xm), 0))
  aj = as.numeric(fitted(m))
  n0 = nrow(xr)
  en_cf = d$indice[1:n0] > T_pre

  dentro = data.frame(indice = d$indice[1:n0], fecha = d$fecha[1:n0], metodo = met_its,
                      segmento = "Ajuste", prediccion = exp(aj), pred_li = NA, pred_ls = NA,
                      contrafactual = ifelse(en_cf, exp(aj - xb), NA),
                      cf_li = ifelse(en_cf, exp(aj - xb - z * se), NA),
                      cf_ls = ifelse(en_cf, exp(aj - xb + z * se), NA))

  if (is.null(xr_proy)) return(dentro)

  h  = min(nrow(xr_proy), n_fin - n0)
  f  = forecast(m, h = h, xreg = xr_proy[1:h, , drop = FALSE], level = 100 * nivel)
  ix = (n0 + 1):(n0 + h)

  fuera = data.frame(indice = d$indice[ix], fecha = d$fecha[ix], metodo = met_its,
                     segmento = "Pronostico", prediccion = exp(as.numeric(f$mean)),
                     pred_li = exp(as.numeric(f$lower[, 1])), pred_ls = exp(as.numeric(f$upper[, 1])),
                     contrafactual = NA, cf_li = NA, cf_ls = NA)

  bind_rows(dentro, fuera)
}

# contrafactual auto.arima: ajuste en 1:T_pre y pronostico (sin intervenciones) hasta n_fin
pred_cf = function(m, tipo, d, nivel) {

  h   = min(n_fin, nrow(d)) - T_pre
  idx = (T_pre + 1):(T_pre + h)
  f   = if (tipo == "fourier") {
    forecast(m, h = h, level = 100 * nivel, xreg = terminos_fourier(idx, cfa$parametros_cf$K_fourier))
  } else {
    forecast(m, h = h, level = 100 * nivel)
  }

  dentro = data.frame(indice = d$indice[1:T_pre], fecha = d$fecha[1:T_pre], metodo = met_cf,
                      segmento = "Ajuste", prediccion = exp(as.numeric(fitted(m))),
                      pred_li = NA, pred_ls = NA, contrafactual = NA, cf_li = NA, cf_ls = NA)
  fuera  = data.frame(indice = d$indice[idx], fecha = d$fecha[idx], metodo = met_cf,
                      segmento = "Pronostico", prediccion = exp(as.numeric(f$mean)),
                      pred_li = exp(as.numeric(f$lower[, 1])), pred_ls = exp(as.numeric(f$upper[, 1])))
  fuera$contrafactual = fuera$prediccion
  fuera$cf_li = fuera$pred_li
  fuera$cf_ls = fuera$pred_ls

  bind_rows(dentro, fuera)
}

pred = bind_rows(lapply(lista_principio, function(p) {

  d = reg$datos_full[[p]]
  d = d[1:min(n_fin, nrow(d)), ]

  out = bind_rows(
    pred_regresion(reg$modelo_base[[p]], d, nivel_ic),
    pred_its(its$modelo_base[[p]], its$xreg_base[[p]], its$xreg_base_proy[[p]], d, nivel_ic),
    pred_cf(cfa$modelo_cf[[p]], cfa$candidato[[p]], d, nivel_ic))

  out$principio = p
  out$observado = d$DHDt[match(out$indice, d$indice)]
  out
}))

pred = pred %>%
  mutate(metodo    = factor(metodo, levels = metodos),
         principio = factor(principio, levels = lista_principio),
         segmento  = factor(segmento, levels = c("Ajuste", "Pronostico")),
         # diferencia porcentual observado / contrafactual (el observado se toma como fijo)
         cambio_pct    = 100 * (observado / contrafactual - 1),
         cambio_pct_li = 100 * (observado / cf_ls - 1),
         cambio_pct_ls = 100 * (observado / cf_li - 1))

obs_df = bind_rows(lapply(lista_principio, function(p) {
  d = reg$datos_full[[p]]
  d = d[1:min(n_fin, nrow(d)), ]
  data.frame(principio = p, indice = d$indice, fecha = d$fecha, DHDt = d$DHDt)
})) %>% mutate(principio = factor(principio, levels = lista_principio))

write.csv(pred, "salidas/comparacion_predicciones.csv", row.names = FALSE)

############################################################
############ PRECISION DE LA PROYECCION 2023-2025 ##########
############################################################

# error en escala log sobre los meses posteriores al ajuste base, con y sin los meses de desabastecimiento
desab = reg$datos_full[[1]]$indice[as.logical(reg$datos_full[[1]]$desabastecimiento)]

precision = pred %>%
  filter(indice > max(n_ajuste, n_base), !is.na(observado)) %>%
  mutate(e = log(observado) - log(prediccion), es_desab = indice %in% desab) %>%
  group_by(principio, metodo) %>%
  summarise(RMSE_log       = sqrt(mean(e^2)),
            MAPE           = 100 * mean(abs(observado / prediccion - 1)),
            RMSE_log_sin_desab = sqrt(mean(e[!es_desab]^2)),
            cobertura_IC   = mean(observado >= pred_li & observado <= pred_ls),
            .groups = "drop")

print(precision, n = Inf)
write.csv(precision, "salidas/comparacion_precision_proyeccion.csv", row.names = FALSE)

############################################################
######################## GRAFICOS ##########################
############################################################

fecha_de = function(i) reg$datos_full[[1]]$fecha[i]
rango_p1  = rango_fechas(reg$datos_full[[1]]$pandemia1,         reg$datos_full[[1]]$fecha)
rango_des = rango_fechas(reg$datos_full[[1]]$desabastecimiento, reg$datos_full[[1]]$fecha)

zonas = function(des = TRUE) list(
  if (!is.null(rango_p1))  annotate("rect", xmin = rango_p1[1],  xmax = rango_p1[2] + 31,
                                    ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.6),
  if (des && !is.null(rango_des)) annotate("rect", xmin = rango_des[1], xmax = rango_des[2] + 31,
                                           ymin = -Inf, ymax = Inf, fill = "lightblue", alpha = 0.5))

# 1. contrafactual sin intervencion de los tres metodos sobre la ventana comun
grafico_contrafactual = function(pr, ob, titulo = NULL, facetear = FALSE, ncol = 3) {

  cf = pr %>% filter(indice > T_pre, indice <= T_fin_comp, !is.na(contrafactual))
  ob = ob %>% filter(indice <= T_fin_comp)

  ggplot() +
    zonas(des = FALSE) +
    geom_ribbon(data = cf, aes(x = fecha, ymin = cf_li, ymax = cf_ls, fill = metodo), alpha = 0.15) +
    geom_line(data = ob, aes(x = fecha, y = DHDt, colour = "Observado"), linewidth = 0.6) +
    geom_line(data = cf, aes(x = fecha, y = contrafactual, colour = metodo), linewidth = 0.8) +
    geom_vline(xintercept = fecha_de(T_pre + 1), linetype = "dotted") +
    {if (facetear) facet_wrap(~ principio, scales = "free_y", ncol = ncol)} +
    scale_colour_manual(values = colores_linea, breaks = names(colores_linea)) +
    scale_fill_manual(values = colores_metodo, guide = "none") +
    scale_x_date(date_breaks = if (facetear) "2 years" else "1 year", date_labels = "%Y") +
    labs(title = titulo, x = NULL, y = "DHD",
         subtitle = "Contrafactual sin intervencion de cada metodo",
         caption = paste0("Bandas: IC 95% del contrafactual (regresion y ARIMA: varianza de los coeficientes; ",
                          "auto.arima: intervalo de pronostico).\n",
                          "Zona gris: pandemia (fase 1). Linea punteada: inicio del contrafactual (marzo de 2020).")) +
    theme_tesis(base_size = if (facetear) 10 else 11) +
    guides(colour = guide_legend(nrow = 2))
}

# 2. prediccion de cada modelo: ajuste (linea continua) y pronostico (discontinua) hasta n_fin
grafico_prediccion = function(pr, ob, titulo = NULL, facetear = FALSE, ncol = 3) {

  fuera = pr %>% filter(segmento == "Pronostico")

  ggplot() +
    zonas() +
    geom_ribbon(data = fuera, aes(x = fecha, ymin = pred_li, ymax = pred_ls, fill = metodo), alpha = 0.12) +
    geom_line(data = ob, aes(x = fecha, y = DHDt, colour = "Observado"), linewidth = 0.6) +
    geom_line(data = pr, aes(x = fecha, y = prediccion, colour = metodo, linetype = segmento,
                             group = interaction(metodo, segmento)), linewidth = 0.75) +
    geom_vline(xintercept = fecha_de(c(T_pre, n_base)) + 15, linetype = "dotted") +
    {if (facetear) facet_wrap(~ principio, scales = "free_y", ncol = ncol)} +
    scale_colour_manual(values = colores_linea, breaks = names(colores_linea)) +
    scale_fill_manual(values = colores_metodo, guide = "none") +
    scale_linetype_manual(values = c("Ajuste" = "solid", "Pronostico" = "dashed")) +
    scale_x_date(date_breaks = if (facetear) "2 years" else "1 year", date_labels = "%Y") +
    labs(title = titulo, x = NULL, y = "DHD",
         subtitle = "Prediccion de cada modelo: ajuste y pronostico",
         caption = paste0("Regresion y ARIMA con intervencion: ajuste en enero de 2017 a diciembre de 2022 y ",
                          "pronostico sin desabastecimiento.\n",
                          "auto.arima: ajuste hasta febrero de 2020 y pronostico sin intervencion. ",
                          "Bandas: intervalo de prediccion 95%.\n",
                          "Zona gris: pandemia (fase 1). Zona azul: desabastecimiento. ",
                          "Lineas punteadas: fin de cada ventana de ajuste.")) +
    theme_tesis(base_size = if (facetear) 10 else 11) +
    theme(legend.box = "vertical") +
    guides(colour = guide_legend(order = 1, nrow = 2), linetype = guide_legend(order = 2))
}

# 3. diferencia porcentual observado / contrafactual de los tres metodos
grafico_diferencia = function(pr, ncol = 3) {

  cf = pr %>% filter(indice > T_pre, indice <= T_fin_comp, !is.na(contrafactual))

  ggplot(cf, aes(x = fecha, y = cambio_pct, colour = metodo, fill = metodo)) +
    zonas(des = FALSE) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_ribbon(aes(ymin = cambio_pct_li, ymax = cambio_pct_ls), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.7) +
    facet_wrap(~ principio, scales = "free_y", ncol = ncol) +
    scale_colour_manual(values = colores_metodo) +
    scale_fill_manual(values = colores_metodo, guide = "none") +
    scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
    labs(x = NULL, y = "Diferencia observado frente al contrafactual (%)",
         caption = "Observado respecto al contrafactual de cada metodo, con IC 95% del contrafactual.") +
    theme_tesis(base_size = 10)
}

# un grafico por principio activo (se muestran y se guardan)
for (p in lista_principio) {
  pr = pred[pred$principio == p, ]
  ob = obs_df[obs_df$principio == p, ]

  g1 = grafico_contrafactual(pr, ob, titulo = p)
  g2 = grafico_prediccion(pr, ob, titulo = p)
  print(g1); print(g2)

  guarda_gg(g1, paste(p, "- contrafactual"), dir_graficos)
  guarda_gg(g2, paste(p, "- prediccion"),    dir_graficos)
}

# paneles con todos los principios activos
alto_panel = 2.6 * ceiling(length(lista_principio) / 3) + 1.5

g_panel_cf   = grafico_contrafactual(pred, obs_df, facetear = TRUE)
g_panel_pred = grafico_prediccion(pred, obs_df, facetear = TRUE)
g_panel_dif  = grafico_diferencia(pred)

guarda_gg(g_panel_cf,   "panel contrafactual",         dir_graficos, ancho = 11, alto = alto_panel)
guarda_gg(g_panel_pred, "panel prediccion",            dir_graficos, ancho = 11, alto = alto_panel)
guarda_gg(g_panel_dif,  "panel diferencia porcentual", dir_graficos, ancho = 11, alto = alto_panel)

g_panel_cf
g_panel_pred
g_panel_dif
