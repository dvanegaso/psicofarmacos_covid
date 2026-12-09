# grafico del contrafactual auto.arima sin intervencion con IC 95% bootstrap, proyectado sobre los datos observados
#   contrafactual auto.arima (salidas/modelos_contrafactual_autoarima.RData)
# no se reajusta ningun modelo ni se repite el bootstrap: todo sale de contrafact_df. Solo grafica el
# contrafactual; la proyeccion 2023-2025 y la precision siguen en comparacion_predicciones_bootstrap.R. Las
# salidas van a una carpeta propia para no pisar las de ese script.

rm(list = ls())

library(dplyr)
library(ggplot2)

#
# v0.2: solo el contrafactual auto.arima; panel de todos los principios en 7 filas x 2 columnas
# v0.1: contrafactual de los tres metodos con su IC bootstrap sobre el observado

# directorio del script en RStudio (desde Rscript se usa el directorio actual)
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
source("funciones_comunes.R")

############################################################
######################## PARAMETROS ########################
############################################################

archivo_cf = "salidas/modelos_contrafactual_autoarima.RData"

T_fin_comp  = 72    # ultimo mes del contrafactual (diciembre de 2022)
inicio_graf = 1     # primer mes del observado que se grafica (1 = enero de 2017; 25 = enero de 2019)
escala_log  = TRUE  # coherente con el modelo (log(DHD))
banda       = "ip"  # "ip": intervalo de prediccion bootstrap (pred_li, pred_ls; incluye el ruido mensual)
                    # "ic": IC de confianza bootstrap del contrafactual (cf_li, cf_ls; solo parametros)

# las bandas se acotan a [factor_piso x minimo, factor_techo x maximo] del observado de cada principio
factor_piso  = 0.5
factor_techo = 2

# panel con todos los principios: filas x columnas y tamano (pulgadas)
nrow_panel  = 7
ncol_panel  = 2
alto_fila   = 1.7
ancho_panel = 9

color_cf = "#7570B3"

dir_graficos = "graficos contrafactual bootstrap"
formatos     = c("png")  # c("png", "pdf") guarda tambien vectorial para LaTeX
dpi_fig      = 300

dir.create(dir_graficos, showWarnings = FALSE, recursive = TRUE)

############################################################
######################## CARGA #############################
############################################################

cfa = new.env(); load(archivo_cf, envir = cfa)

lista_principio = cfa$lista_principio
metodo_cf       = cfa$parametros_cf$metodo
T_pre           = cfa$parametros_cf$T_pre   # fin del ajuste (febrero de 2020)

if (length(lista_principio) > nrow_panel * ncol_panel)
  cat("Aviso:", length(lista_principio), "principios no caben en", nrow_panel, "x", ncol_panel,
      "; se agregan filas\n")

obs_df = bind_rows(lapply(lista_principio, function(p) {
  d = cfa$datos[[p]]
  d = d[d$indice >= inicio_graf & d$indice <= T_fin_comp, ]
  data.frame(principio = p, indice = d$indice, fecha = as.Date(d$fecha), DHDt = d$DHDt)
})) %>% mutate(principio = factor(principio, levels = lista_principio))

# la banda elegida se renombra a cf_li / cf_ls para el resto del script
col_banda = if (banda == "ip") c("pred_li", "pred_ls") else c("cf_li", "cf_ls")
nombre_banda = if (banda == "ip") {
  "intervalo de prediccion 95% bootstrap (parametros e innovaciones futuras)"
} else {
  "IC 95% bootstrap del contrafactual (percentil; incertidumbre de los parametros)"
}
esquema = if (is.null(cfa$parametros_cf$esquema_boot)) "" else paste0(", ", cfa$parametros_cf$esquema_boot)

cf_boot = cfa$contrafact_df %>%
  select(principio, indice, fecha, observado, contrafactual, cf_li = all_of(col_banda[1]),
         cf_ls = all_of(col_banda[2])) %>%
  filter(principio %in% lista_principio, indice > T_pre, indice <= T_fin_comp) %>%
  mutate(principio = factor(principio, levels = lista_principio))

############################################################
############ BANDAS ACOTADAS PARA LA ESCALA LOG ############
############################################################

# li_graf y ls_graf: limites acotados por principio; cf_li y cf_ls no se modifican
lim = obs_df %>%
  filter(is.finite(DHDt), DHDt > 0) %>%
  group_by(principio) %>%
  summarise(piso = factor_piso * min(DHDt), techo = factor_techo * max(DHDt), .groups = "drop")

cf_graf = cf_boot %>%
  left_join(lim, by = "principio") %>%
  mutate(acotado_li = is.na(cf_li) | cf_li <= piso,
         acotado_ls = is.na(cf_ls) | cf_ls >= techo,
         li_graf    = ifelse(acotado_li, piso,  cf_li),
         ls_graf    = ifelse(acotado_ls, techo, cf_ls)) %>%
  select(-piso, -techo)

cat("\nLimites del IC acotados para el grafico: inferior", sum(cf_graf$acotado_li),
    "y superior", sum(cf_graf$acotado_ls), "de", nrow(cf_graf), "meses\n")

############################################################
######################## GRAFICOS ##########################
############################################################

d1       = cfa$datos[[1]]
fecha_de = function(i) as.Date(d1$fecha[d1$indice == i])
rango_p1 = rango_fechas(as.numeric(d1$pandemia1), as.Date(d1$fecha))

colores_linea = c("Observado" = "black", setNames(color_cf, metodo_cf))

# silencia solo el aviso esperado de la zona sombreada (ymin = 0 -> -Inf en escala log)
sin_aviso_log = function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("infinite values", conditionMessage(w))) invokeRestart("muffleWarning")
  })
}

zona = function(r, color, alpha) {
  if (is.null(r)) NULL else annotate("rect", xmin = r[1], xmax = r[2] + 31,
                                     ymin = if (escala_log) 0 else -Inf, ymax = Inf,
                                     fill = color, alpha = alpha)
}

grafico_cf = function(cf, ob, titulo = NULL, panel = FALSE) {

  ggplot() +
    zona(rango_p1, "grey85", 0.6) +
    geom_ribbon(data = cf, aes(x = fecha, ymin = li_graf, ymax = ls_graf), fill = color_cf, alpha = 0.25) +
    geom_line(data = ob, aes(x = fecha, y = DHDt, colour = "Observado"), linewidth = 0.5) +
    geom_line(data = cf, aes(x = fecha, y = contrafactual, colour = metodo_cf), linewidth = 0.8) +
    geom_vline(xintercept = fecha_de(T_pre + 1), linetype = "dotted") +
    {if (panel) facet_wrap(~ principio, scales = "free_y", ncol = ncol_panel,
                           nrow = max(nrow_panel, ceiling(length(lista_principio) / ncol_panel)))} +
    scale_colour_manual(values = colores_linea, breaks = names(colores_linea)) +
    scale_x_date(date_breaks = if (panel) "2 years" else "1 year", date_labels = "%Y") +
    {if (escala_log) scale_y_log10()} +
    labs(title = titulo, x = NULL, y = if (escala_log) "DHD (escala log)" else "DHD",
         subtitle = paste0("Contrafactual auto.arima sin intervencion con ",
                           if (banda == "ip") "intervalo de prediccion" else "IC", " 95% bootstrap"),
         caption = paste0("Banda: ", nombre_banda, esquema, "; ",
                          "acotada a [", factor_piso, ", ", factor_techo, "] veces el rango observado.\n",
                          "Zona gris: pandemia (fase 1). Linea punteada: inicio del contrafactual (marzo de 2020).")) +
    theme_tesis(base_size = if (panel) 9 else 11) +
    guides(colour = guide_legend(nrow = 1))
}

# un grafico por principio activo
for (p in lista_principio) {
  g = grafico_cf(cf_graf[cf_graf$principio == p, ], obs_df[obs_df$principio == p, ], titulo = p)
  sin_aviso_log({
    print(g)
    guarda_gg(g, paste(p, "- contrafactual auto.arima bootstrap"), dir_graficos, ancho = 8, alto = 5)
  })
}

# panel 7 x 2 con todos los principios activos
alto_panel = alto_fila * max(nrow_panel, ceiling(length(lista_principio) / ncol_panel)) + 1.8
g_panel    = grafico_cf(cf_graf, obs_df, panel = TRUE)

sin_aviso_log({
  guarda_gg(g_panel, "panel contrafactual auto.arima bootstrap", dir_graficos,
            ancho = ancho_panel, alto = alto_panel)
  print(g_panel)
})
