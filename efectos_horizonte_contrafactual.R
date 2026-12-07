# efecto de la pandemia a 6, 12 y 24 meses: cambio relativo de lo observado frente al contrafactual
# bootstrap de cada metodo (regresion segmentada, ARIMA con intervencion y contrafactual auto.arima)
# no se reajusta ningun modelo: se leen las tablas de contrafactual guardadas por cada script

rm(list = ls())

library(dplyr)
library(ggplot2)

#
# v0.1: cambio relativo observado / contrafactual con IC 95% y p-valor bootstrap a 6, 12 y 24 meses desde
#       marzo de 2020 (mes 1); tablas larga y ancha (CSV), tabla LaTeX por horizonte y graficos tipo forest;
#       tabla de validacion con RMSE (log) y cobertura empirica por principio y metodo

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

T_inicio  = 39            # marzo de 2020 (indice 1 = enero de 2017); cuenta como mes 1
horizontes = c(6, 12, 24) # meses desde marzo de 2020: mes h = indice T_inicio + h - 1

dir_graficos = "graficos significancia/horizontes"
formatos     = c("png")  # c("png", "pdf") guarda tambien vectorial para LaTeX
dpi_fig      = 300

dir.create("salidas",    showWarnings = FALSE)
dir.create(dir_graficos, showWarnings = FALSE, recursive = TRUE)

meses_es = c("enero", "febrero", "marzo", "abril", "mayo", "junio", "julio", "agosto",
             "septiembre", "octubre", "noviembre", "diciembre")
mes_texto = function(f) paste(meses_es[as.integer(format(f, "%m"))], "de", format(f, "%Y"))

############################################################
######################## CARGA #############################
############################################################

reg = new.env(); load(archivo_reg, envir = reg)
its = new.env(); load(archivo_its, envir = its)
cfa = new.env(); load(archivo_cf,  envir = cfa)

lista_principio = Reduce(intersect, list(reg$lista_principio, its$lista_principio, cfa$lista_principio))
metodos = c(reg$parametros_reg$metodo, its$parametros_its$metodo, cfa$parametros_cf$metodo)
colores_metodo = setNames(c("#1B9E77", "#D95F02", "#7570B3"), metodos)

columnas_cf = c("principio", "metodo", "indice", "fecha", "observado", "contrafactual", "cf_li", "cf_ls",
                "razon", "razon_li", "razon_ls", "cambio_pct", "cambio_pct_li", "cambio_pct_ls",
                "p_valor", "signif")

cf_boot = bind_rows(reg$cf_boot_reg[, columnas_cf],
                    its$cf_boot_its[, columnas_cf],
                    cfa$contrafact_df[, columnas_cf]) %>%
  filter(principio %in% lista_principio)

############################################################
################ EFECTOS A 6, 12 Y 24 MESES ################
############################################################

# indice y fecha de cada horizonte
mapa_h = data.frame(meses_desde_marzo_2020 = horizontes, indice = T_inicio + horizontes - 1)
mapa_h$fecha = cf_boot$fecha[match(mapa_h$indice, cf_boot$indice)]
mapa_h$mes   = mes_texto(as.Date(mapa_h$fecha))

cat("Horizontes (marzo de 2020 = mes 1):\n")
print(mapa_h, row.names = FALSE)

efectos_h = cf_boot %>%
  inner_join(mapa_h %>% select(meses_desde_marzo_2020, indice), by = "indice") %>%
  mutate(significativo = factor(ifelse(!is.na(p_valor) & p_valor < 0.05, "Si", "No"), levels = c("No", "Si")),
         metodo    = factor(metodo, levels = metodos),
         principio = factor(principio, levels = lista_principio)) %>%
  select(principio, metodo, meses_desde_marzo_2020, indice, fecha, observado, contrafactual, cf_li, cf_ls,
         razon, razon_li, razon_ls, cambio_pct, cambio_pct_li, cambio_pct_ls, p_valor, signif, significativo) %>%
  arrange(meses_desde_marzo_2020, principio, metodo)

# aviso si a algun metodo le falta un horizonte (contrafactual mas corto que 24 meses)
faltan = expand.grid(principio = lista_principio, metodo = metodos, meses_desde_marzo_2020 = horizontes) %>%
  anti_join(efectos_h %>% mutate(principio = as.character(principio), metodo = as.character(metodo)),
            by = c("principio", "metodo", "meses_desde_marzo_2020"))
if (nrow(faltan) > 0) {
  cat("\nAviso: combinaciones sin contrafactual en ese horizonte:\n"); print(faltan)
}

# tabla ancha: una fila por principio y horizonte, una columna por metodo con "cambio % [IC] p"
formato_efecto = function(x, li, ls, p, s) {
  ifelse(is.na(x), "",
         sprintf("%+.1f%% [%+.1f; %+.1f] p %s%s", x, li, ls,
                 ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p)), ifelse(s == "", "", paste0(" ", s))))
}

efectos_h_ancho = efectos_h %>%
  mutate(efecto = formato_efecto(cambio_pct, cambio_pct_li, cambio_pct_ls, p_valor, signif)) %>%
  select(meses_desde_marzo_2020, principio, metodo, efecto) %>%
  tidyr::pivot_wider(names_from = metodo, values_from = efecto) %>%
  arrange(meses_desde_marzo_2020, principio)

print(tibble::as_tibble(efectos_h) %>% select(meses_desde_marzo_2020, principio, metodo, cambio_pct,
                                              cambio_pct_li, cambio_pct_ls, p_valor, signif), n = Inf)

write.csv(efectos_h,       "salidas/efectos_horizonte_contrafactual.csv",       row.names = FALSE)
write.csv(efectos_h_ancho, "salidas/efectos_horizonte_contrafactual_ancho.csv", row.names = FALSE)

############################################################
############ VALIDACION: RMSE Y COBERTURA ##################
############################################################

# regresion y ARIMA con intervencion: proyeccion 2023-2025 del modelo base frente a lo observado, sin los
# meses de desabastecimiento (evento que el modelo base no incluye; sus fechas vienen de la base de datos)
#   misma tabla que "precision" en comparacion_predicciones_bootstrap.R:
#   RMSE_log, MAPE y cobertura_IP con todos los meses; RMSE_log_sin_desab y cobertura_sin_desab sin los
#   meses de desabastecimiento (las que corresponden a la validacion)
# contrafactual auto.arima: no tiene proyeccion 2023-2025; se reporta el RMSE de su validacion por origen
# movil (pronosticos a 6 meses dentro del periodo previo, escala log) y no tiene cobertura
desab = reg$datos_full[[1]]$indice[as.logical(reg$datos_full[[1]]$desabastecimiento)]

validacion_proy = bind_rows(reg$proy_boot_reg, its$proy_boot_its) %>%
  filter(principio %in% lista_principio) %>%
  mutate(e = log(observado) - log(prediccion), es_desab = indice %in% desab) %>%
  group_by(principio, metodo) %>%
  summarise(RMSE_log            = sqrt(mean(e^2)),
            MAPE                = 100 * mean(abs(observado / prediccion - 1)),
            cobertura_IP        = mean(dentro_ic),
            RMSE_log_sin_desab  = sqrt(mean(e[!es_desab]^2)),
            cobertura_sin_desab = mean(dentro_ic[!es_desab]),
            .groups = "drop") %>%
  mutate(tipo_validacion = "Proyeccion 2023-2025")

validacion_cf = cfa$info_modelo_df %>%
  filter(principio %in% lista_principio) %>%
  transmute(principio, metodo = cfa$parametros_cf$metodo,
            RMSE_log = rmse_val, MAPE = NA_real_, cobertura_IP = NA_real_,
            RMSE_log_sin_desab = NA_real_, cobertura_sin_desab = NA_real_,
            tipo_validacion = "Origen movil, pronosticos a 6 meses (2019-2020)")

validacion = bind_rows(validacion_proy, validacion_cf) %>%
  mutate(metodo    = factor(metodo, levels = metodos),
         principio = factor(principio, levels = lista_principio)) %>%
  arrange(principio, metodo)

cat("\nValidacion por principio y metodo (RMSE en escala log; cobertura del IP 95% bootstrap):\n")
print(tibble::as_tibble(validacion) %>% select(-tipo_validacion), n = Inf)

# resumen por metodo (mediana entre principios)
validacion_resumen = validacion %>%
  group_by(metodo, tipo_validacion) %>%
  summarise(RMSE_log_sin_desab_mediana  = median(RMSE_log_sin_desab, na.rm = TRUE),
            cobertura_sin_desab_mediana = median(cobertura_sin_desab, na.rm = TRUE),
            principios_cobertura_bajo_0.80 = sum(cobertura_sin_desab < 0.80, na.rm = TRUE),
            RMSE_log_mediana            = median(RMSE_log, na.rm = TRUE),
            .groups = "drop")
print(validacion_resumen)

write.csv(validacion,         "salidas/validacion_rmse_cobertura.csv",         row.names = FALSE)
write.csv(validacion_resumen, "salidas/validacion_rmse_cobertura_resumen.csv", row.names = FALSE)

############################################################
######################## TABLA LATEX #######################
############################################################

# una tabla por horizonte: principio x metodo, con cambio % e IC 95% y estrellas de significancia
celda_tex = function(x, li, ls, s) {
  ifelse(is.na(x), "---",
         sprintf("$%+.1f$ {\\footnotesize [$%+.1f$; $%+.1f$]}%s", x, li, ls,
                 ifelse(s == "" | s == ".", "", paste0("$^{", gsub("\\*", "\\\\ast", s), "}$"))))
}

tex = c("% Generado por efectos_horizonte_contrafactual.R; requiere booktabs",
        "% Celdas: cambio % de lo observado frente al contrafactual [IC 95% bootstrap]")
for (h in horizontes) {
  d = efectos_h %>% filter(meses_desde_marzo_2020 == h) %>%
    mutate(celda = celda_tex(cambio_pct, cambio_pct_li, cambio_pct_ls, signif)) %>%
    select(principio, metodo, celda) %>%
    tidyr::pivot_wider(names_from = metodo, values_from = celda) %>%
    arrange(principio)
  fila_mes = mapa_h$mes[mapa_h$meses_desde_marzo_2020 == h]
  tex = c(tex, "",
          "\\begin{table}[htbp]", "\\centering", "\\small",
          sprintf("\\caption{Cambio relativo de la DHD observada frente al contrafactual a %d meses desde marzo de 2020 (%s).}", h, fila_mes),
          sprintf("\\label{tab:efecto_%d_meses}", h),
          "\\begin{tabular}{lccc}", "\\toprule",
          "Principio activo & Regresi\\'on segmentada & ARIMA con intervenci\\'on & Contrafactual auto.arima \\\\",
          "\\midrule",
          apply(d, 1, function(r) paste0(paste(c(r[["principio"]], r[metodos]), collapse = " & "), " \\\\")),
          "\\bottomrule", "\\end{tabular}",
          "\\par\\smallskip{\\footnotesize IC 95\\% y p-valor bootstrap. $^{\\ast}\\,p < 0.05$; $^{\\ast\\ast}\\,p < 0.01$; $^{\\ast\\ast\\ast}\\,p < 0.001$.}",
          "\\end{table}")
}
# tabla de validacion: RMSE (log) y cobertura por principio y metodo
v = validacion %>%
  mutate(celda = ifelse(is.na(cobertura_sin_desab), sprintf("%.3f", RMSE_log),
                        sprintf("%.3f & %.2f", RMSE_log_sin_desab, cobertura_sin_desab))) %>%
  select(principio, metodo, celda) %>%
  tidyr::pivot_wider(names_from = metodo, values_from = celda) %>%
  arrange(principio)

tex = c(tex, "",
        "\\begin{table}[htbp]", "\\centering", "\\small",
        "\\caption{Validaci\\'on de los modelos: RMSE en escala log y cobertura emp\\'irica del intervalo de predicci\\'on bootstrap al 95\\%.}",
        "\\label{tab:validacion_rmse_cobertura}",
        "\\begin{tabular}{lccccc}", "\\toprule",
        " & \\multicolumn{2}{c}{Regresi\\'on segmentada} & \\multicolumn{2}{c}{ARIMA con intervenci\\'on} & Contrafactual auto.arima \\\\",
        "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5} \\cmidrule(lr){6-6}",
        "Principio activo & RMSE & Cobertura & RMSE & Cobertura & RMSE \\\\",
        "\\midrule",
        apply(v, 1, function(r) paste0(paste(c(r[["principio"]], r[metodos]), collapse = " & "), " \\\\")),
        "\\bottomrule", "\\end{tabular}",
        "\\par\\smallskip{\\footnotesize Regresi\\'on y ARIMA: proyecci\\'on del modelo base sobre 2023--2025, sin los meses de desabastecimiento. Contrafactual auto.arima: validaci\\'on por origen m\\'ovil con pron\\'osticos a 6 meses dentro del periodo previo a la pandemia.}",
        "\\end{table}")

writeLines(tex, "salidas/efectos_horizonte_contrafactual.tex")

############################################################
######################## GRAFICOS ##########################
############################################################

# forest: razon observado / contrafactual (escala log) con IC 95% bootstrap; un color por metodo y punto
# relleno si p < 0.05
grafico_horizonte = function(df, titulo = NULL, facetear = FALSE) {

  df$principio = factor(df$principio, levels = rev(lista_principio))
  df$panel     = factor(paste(df$meses_desde_marzo_2020, "meses"), levels = paste(horizontes, "meses"))

  ggplot(df, aes(y = principio, x = razon, xmin = razon_li, xmax = razon_ls, colour = metodo)) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    geom_errorbar(width = 0.3, position = position_dodge(width = 0.7)) +
    geom_point(aes(shape = significativo), size = 2, fill = "white",
               position = position_dodge(width = 0.7)) +
    {if (facetear) facet_wrap(~ panel, nrow = 1)} +
    scale_x_log10() +
    scale_colour_manual(values = colores_metodo) +
    scale_shape_manual(values = c("No" = 21, "Si" = 16), drop = FALSE,
                       labels = c("No" = "p >= 0.05", "Si" = "p < 0.05")) +
    labs(title = titulo, x = "Razon observado / contrafactual con IC 95% bootstrap (escala log)", y = NULL,
         caption = "Marzo de 2020 = mes 1. Punto relleno: p < 0.05.") +
    theme_tesis() +
    theme(legend.box = "vertical") +
    guides(colour = guide_legend(order = 1, nrow = 2), shape = guide_legend(order = 2))
}

alto = 0.45 * length(lista_principio) + 2.5

for (h in horizontes) {
  d = efectos_h %>% filter(meses_desde_marzo_2020 == h)
  g = grafico_horizonte(d, paste0("Efecto a ", h, " meses (", mapa_h$mes[mapa_h$meses_desde_marzo_2020 == h], ")"))
  print(g)
  guarda_gg(g, paste("efecto a", h, "meses desde marzo 2020"), dir_graficos, ancho = 8, alto = alto)
}

g_todos = grafico_horizonte(efectos_h, "Efecto de la pandemia a 6, 12 y 24 meses", facetear = TRUE)
print(g_todos)
guarda_gg(g_todos, "efecto por horizonte - panel", dir_graficos, ancho = 12, alto = alto)
