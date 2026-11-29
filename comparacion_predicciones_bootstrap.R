# comparacion grafica de los tres modelamientos de la media con intervalos bootstrap:
#   regresion segmentada con errores Newey-West   (salidas/modelos_regresion_NW.RData)
#   ARIMA con intervencion                         (salidas/modelos_arima_intervencion.RData)
#   contrafactual auto.arima                       (salidas/modelos_contrafactual_autoarima.RData)
# no se reajusta ningun modelo: todo sale de las tablas bootstrap guardadas por cada script

rm(list = ls())

library(dplyr)
library(ggplot2)

#
# v0.3: solo dos intervalos, ambos bootstrap: (1) IC del contrafactual de los tres metodos (marzo de 2020 a
#       diciembre de 2022, un color por metodo) y (2) intervalo de prediccion de la proyeccion 2023-2025 de
#       la regresion y del ARIMA con intervencion, para evaluar la solidez de los modelos; precision y
#       cobertura de la proyeccion
# v0.2: el contrafactual y la diferencia porcentual usan los IC de confianza bootstrap
# v0.1: contrafactual, prediccion, diferencia porcentual y precision de la proyeccion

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

n_fin      = 108   # ultimo mes mostrado (diciembre de 2025)
T_fin_comp = 72    # ultimo mes del contrafactual comun (diciembre de 2022, fin del ajuste base)

dir_graficos = "graficos comparacion predicciones"
formatos     = c("png")  # c("png", "pdf") guarda tambien vectorial para LaTeX
dpi_fig      = 300

dir.create("salidas",    showWarnings = FALSE)
dir.create(dir_graficos, showWarnings = FALSE, recursive = TRUE)

############################################################
######################## CARGA #############################
############################################################

# cada archivo en su propio entorno (los tres usan nombres como modelo_base o datos)
reg = new.env(); load(archivo_reg, envir = reg)
its = new.env(); load(archivo_its, envir = its)
cfa = new.env(); load(archivo_cf,  envir = cfa)

lista_principio = Reduce(intersect, list(reg$lista_principio, its$lista_principio, cfa$lista_principio))

met_reg = reg$parametros_reg$metodo
met_its = its$parametros_its$metodo
met_cf  = cfa$parametros_cf$metodo
metodos = c(met_reg, met_its, met_cf)

colores_metodo = setNames(c("#1B9E77", "#D95F02", "#7570B3"), metodos)
colores_linea  = c("Observado" = "black", colores_metodo)

T_pre  = cfa$parametros_cf$T_pre     # fin del ajuste del contrafactual auto.arima (febrero de 2020)
n_base = reg$parametros_reg$n_ajuste # fin del ajuste base de regresion y ARIMA (diciembre de 2022)

# observados
obs_df = bind_rows(lapply(lista_principio, function(p) {
  d = reg$datos_full[[p]]
  d = d[1:min(n_fin, nrow(d)), ]
  data.frame(principio = p, indice = d$indice, fecha = d$fecha, DHDt = d$DHDt)
})) %>% mutate(principio = factor(principio, levels = lista_principio))

############################################################
######## 1. CONTRAFACTUAL CON IC BOOTSTRAP (3 METODOS) #####
############################################################

columnas_cf = c("principio", "metodo", "indice", "fecha", "observado", "contrafactual", "cf_li", "cf_ls",
                "se_log", "n_boot", "razon", "razon_li", "razon_ls", "cambio_pct", "cambio_pct_li",
                "cambio_pct_ls", "p_valor", "signif")

cf_boot = bind_rows(reg$cf_boot_reg[, columnas_cf],
                    its$cf_boot_its[, columnas_cf],
                    cfa$contrafact_df[, columnas_cf]) %>%
  filter(principio %in% lista_principio, indice > T_pre, indice <= T_fin_comp) %>%
  mutate(metodo    = factor(metodo, levels = metodos),
         principio = factor(principio, levels = lista_principio))

write.csv(cf_boot, "salidas/comparacion_contrafactual_bootstrap.csv", row.names = FALSE)

############################################################
######## 2. PROYECCION 2023-2025 CON IP BOOTSTRAP ##########
############################################################

columnas_pr = c("principio", "metodo", "indice", "fecha", "observado", "prediccion", "pred_li", "pred_ls",
                "n_boot", "dentro_ic")

proy_boot = bind_rows(reg$proy_boot_reg[, columnas_pr],
                      its$proy_boot_its[, columnas_pr]) %>%
  filter(principio %in% lista_principio, indice > n_base, indice <= n_fin) %>%
  mutate(metodo    = factor(metodo, levels = metodos[1:2]),
         principio = factor(principio, levels = lista_principio))

# precision y cobertura de la proyeccion (escala log), con y sin los meses de desabastecimiento
desab = reg$datos_full[[1]]$indice[as.logical(reg$datos_full[[1]]$desabastecimiento)]

precision = proy_boot %>%
  mutate(e = log(observado) - log(prediccion), es_desab = indice %in% desab) %>%
  group_by(principio, metodo) %>%
  summarise(RMSE_log           = sqrt(mean(e^2)),
            MAPE               = 100 * mean(abs(observado / prediccion - 1)),
            cobertura_IP       = mean(dentro_ic),
            RMSE_log_sin_desab = sqrt(mean(e[!es_desab]^2)),
            cobertura_sin_desab = mean(dentro_ic[!es_desab]),
            .groups = "drop")

print(precision, n = Inf)

write.csv(proy_boot, "salidas/comparacion_proyeccion_bootstrap.csv",       row.names = FALSE)
write.csv(precision, "salidas/comparacion_precision_proyeccion.csv",       row.names = FALSE)

############################################################
######################## GRAFICOS ##########################
############################################################

fecha_de  = function(i) reg$datos_full[[1]]$fecha[i]
rango_p1  = rango_fechas(reg$datos_full[[1]]$pandemia1,         reg$datos_full[[1]]$fecha)
rango_des = rango_fechas(reg$datos_full[[1]]$desabastecimiento, reg$datos_full[[1]]$fecha)

zona = function(r, color, alpha) {
  if (is.null(r)) NULL else annotate("rect", xmin = r[1], xmax = r[2] + 31, ymin = -Inf, ymax = Inf,
                                     fill = color, alpha = alpha)
}

# 1. contrafactual sin intervencion de los tres metodos con IC 95% bootstrap
grafico_contrafactual = function(cf, ob, titulo = NULL, facetear = FALSE, ncol = 3) {

  ob = ob %>% filter(indice <= T_fin_comp)

  ggplot() +
    zona(rango_p1, "grey85", 0.6) +
    geom_ribbon(data = cf, aes(x = fecha, ymin = cf_li, ymax = cf_ls, fill = metodo), alpha = 0.18) +
    geom_line(data = ob, aes(x = fecha, y = DHDt, colour = "Observado"), linewidth = 0.6) +
    geom_line(data = cf, aes(x = fecha, y = contrafactual, colour = metodo), linewidth = 0.8) +
    geom_vline(xintercept = fecha_de(T_pre + 1), linetype = "dotted") +
    {if (facetear) facet_wrap(~ principio, scales = "free_y", ncol = ncol)} +
    scale_colour_manual(values = colores_linea, breaks = names(colores_linea)) +
    scale_fill_manual(values = colores_metodo, guide = "none") +
    scale_x_date(date_breaks = if (facetear) "2 years" else "1 year", date_labels = "%Y") +
    labs(title = titulo, x = NULL, y = "DHD",
         subtitle = "Contrafactual sin intervencion de cada metodo",
         caption = paste0("Bandas: IC 95% bootstrap del contrafactual (percentil; incertidumbre de los parametros).\n",
                          "Zona gris: pandemia (fase 1). Linea punteada: inicio del contrafactual (marzo de 2020).")) +
    theme_tesis(base_size = if (facetear) 10 else 11) +
    guides(colour = guide_legend(nrow = 2))
}

# 2. proyeccion 2023-2025 de la regresion y del ARIMA con intervencion con IP 95% bootstrap
grafico_proyeccion = function(pr, ob, titulo = NULL, facetear = FALSE, ncol = 3) {

  ggplot() +
    zona(rango_des, "lightblue", 0.5) +
    geom_ribbon(data = pr, aes(x = fecha, ymin = pred_li, ymax = pred_ls, fill = metodo), alpha = 0.18) +
    geom_line(data = ob, aes(x = fecha, y = DHDt, colour = "Observado"), linewidth = 0.6) +
    geom_line(data = pr, aes(x = fecha, y = prediccion, colour = metodo), linewidth = 0.8,
              linetype = "dashed") +
    geom_point(data = pr %>% filter(!dentro_ic), aes(x = fecha, y = observado, colour = metodo),
               shape = 4, size = 1.8, show.legend = FALSE) +
    geom_vline(xintercept = fecha_de(n_base) + 15, linetype = "dotted") +
    {if (facetear) facet_wrap(~ principio, scales = "free_y", ncol = ncol)} +
    scale_colour_manual(values = colores_linea[1:3], breaks = names(colores_linea)[1:3]) +
    scale_fill_manual(values = colores_metodo[1:2], guide = "none") +
    scale_x_date(date_breaks = if (facetear) "2 years" else "1 year", date_labels = "%Y") +
    labs(title = titulo, x = NULL, y = "DHD",
         subtitle = "Proyeccion 2023-2025 de los modelos base (ajuste en enero de 2017 a diciembre de 2022)",
         caption = paste0("Bandas: intervalo de prediccion 95% bootstrap (parametros e innovaciones futuras). ",
                          "X: observado fuera del intervalo.\n",
                          "La proyeccion no incluye el desabastecimiento (zona azul). ",
                          "Linea punteada: fin de la ventana de ajuste.")) +
    theme_tesis(base_size = if (facetear) 10 else 11) +
    guides(colour = guide_legend(nrow = 1))
}

# un grafico por principio activo (se muestran y se guardan)
for (p in lista_principio) {
  g1 = grafico_contrafactual(cf_boot[cf_boot$principio == p, ], obs_df[obs_df$principio == p, ], titulo = p)
  g2 = grafico_proyeccion(proy_boot[proy_boot$principio == p, ], obs_df[obs_df$principio == p, ], titulo = p)
  print(g1); print(g2)

  guarda_gg(g1, paste(p, "- contrafactual"), dir_graficos)
  guarda_gg(g2, paste(p, "- proyeccion 2023-2025"), dir_graficos)
}

# paneles con todos los principios activos
alto_panel = 2.6 * ceiling(length(lista_principio) / 3) + 1.5

g_panel_cf   = grafico_contrafactual(cf_boot, obs_df, facetear = TRUE)
g_panel_proy = grafico_proyeccion(proy_boot, obs_df, facetear = TRUE)

guarda_gg(g_panel_cf,   "panel contrafactual",           dir_graficos, ancho = 11, alto = alto_panel)
guarda_gg(g_panel_proy, "panel proyeccion 2023-2025",    dir_graficos, ancho = 11, alto = alto_panel)

g_panel_cf
g_panel_proy
