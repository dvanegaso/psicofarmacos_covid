# correccion de Holm por comparaciones multiples sobre los p-valores bootstrap ya calculados
#   regresion segmentada (Newey-West): eventos_reg (p-valor bootstrap-t) y cf_boot_reg (p-valor del contrafactual)
#   ARIMA con intervencion           : eventos_its (bootstrap-t; el pulso queda asintotico) y cf_boot_its
#   contrafactual auto.arima         : contrafact_df (p-valor bootstrap del efecto observado / contrafactual)
# no se reajusta ningun modelo ni se repite el bootstrap: los p-valores salen de los .RData guardados
#
# Holm controla la tasa de error por familia (FWER); se agrega Benjamini-Hochberg (FDR) solo como referencia

rm(list = ls())

library(dplyr)
library(ggplot2)

#
# v0.1: Holm por familia sobre (1) los coeficientes de los eventos y (2) el efecto observado / contrafactual a
#       6, 12 y 24 meses desde T1, con tablas, resumen antes / despues y graficos de significancia ajustados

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

alfa = 0.05

# familia de comparaciones (dentro de cada familia se aplica Holm)
#   "evento" : metodo x modelo x evento (o x horizonte), entre principios activos
#              -> "en cuales principios tuvo efecto este evento"
#   "metodo" : metodo x modelo, todos los eventos (u horizontes) y principios juntos (mas conservador)
familia = "evento"

graficar  = TRUE
dir_holm  = "graficos significancia/holm"
formatos  = c("png")  # c("png", "pdf") guarda tambien vectorial para LaTeX
dpi_fig   = 300

dir.create("salidas", showWarnings = FALSE)
if (graficar) dir.create(dir_holm, showWarnings = FALSE, recursive = TRUE)

titulos = c(pulso_marzo       = "Pulso marzo de 2020 (acaparamiento)",
            pandemia1         = "Pandemia (fase 1)",
            pandemia2         = "Pandemia (fase 2)",
            rampa             = "Cambio de pendiente desde el mes 45 (razon mensual)",
            desabastecimiento = "Desabastecimiento")

etiqueta_modelo = c(base     = "Modelo base (enero de 2017 a diciembre de 2022)",
                    completa = "Serie completa (enero de 2017 a diciembre de 2025)")

############################################################
######################## CARGA #############################
############################################################

reg = new.env(); load(archivo_reg, envir = reg)
its = new.env(); load(archivo_its, envir = its)
cfa = new.env(); load(archivo_cf,  envir = cfa)

lista_principio = Reduce(intersect, list(reg$lista_principio, its$lista_principio, cfa$lista_principio))

met_reg = reg$parametros_reg$metodo
met_its = its$parametros_its$metodo
met_cf  = cfa$parametros_cf$metodo

# p-valor minimo alcanzable con B replicas (para advertir si una familia es demasiado grande)
p_min = c(setNames(2 / (reg$parametros_reg$B_boot + 1), met_reg),
          setNames(2 / (its$parametros_its$B_boot + 1), met_its),
          setNames(2 / (cfa$parametros_cf$B_boot  + 1), met_cf))

############################################################
######################## FUNCIONES #########################
############################################################

# Holm y BH ignorando NA: m = numero de p-valores disponibles en la familia
ajusta = function(p, metodo) {
  out = rep(NA_real_, length(p)); ok = !is.na(p)
  if (any(ok)) out[ok] = p.adjust(p[ok], method = metodo)
  out
}

# agrega p_holm, p_bh, estrellas y decision antes / despues dentro de cada familia
aplica_holm = function(df, grupos) {
  df %>%
    group_by(across(all_of(grupos))) %>%
    mutate(m_familia    = sum(!is.na(p_valor)),
           p_holm       = ajusta(p_valor, "holm"),
           p_bh         = ajusta(p_valor, "BH"),
           signif_holm  = estrellas(p_holm),
           signif_sin   = !is.na(p_valor) & p_valor < alfa,
           signif_ajust = !is.na(p_holm)  & p_holm  < alfa) %>%
    ungroup()
}

# advierte las familias en que ni el menor p-valor bootstrap posible sobrevive a Holm
advierte_familias = function(df, grupos) {
  f = df %>% distinct(across(all_of(c(grupos, "m_familia")))) %>%
    mutate(p_min = p_min[as.character(metodo)], umbral_holm = alfa / m_familia) %>%
    filter(p_min * m_familia >= alfa)
  if (nrow(f) > 0) {
    cat("\nAviso: en estas familias el p-valor bootstrap minimo (2 / (B + 1)) no alcanza a ser significativo",
        "tras Holm; haria falta aumentar B o definir familias mas chicas:\n")
    print(f)
  }
}

############################################################
######## 1. COEFICIENTES DE LOS EVENTOS ####################
############################################################

# en el ARIMA, el pulso de marzo de 2020 tiene p-valor asintotico (depende de un solo mes)
usar_asint_its = if (is.null(its$parametros_its$T_pulso)) character(0) else "pulso_marzo"

eventos = bind_rows(
  reg$eventos_reg %>% mutate(metodo = met_reg, tipo_p = "bootstrap-t"),
  its$eventos_its %>% mutate(metodo = met_its,
                             tipo_p = ifelse(evento %in% usar_asint_its, "asintotico", "bootstrap-t"))) %>%
  filter(principio %in% lista_principio)

grupos_ev = if (familia == "evento") c("metodo", "modelo", "evento") else c("metodo", "modelo")
holm_eventos = aplica_holm(eventos, grupos_ev)
advierte_familias(holm_eventos, grupos_ev)

cat("\nEventos: p-valor bootstrap sin ajuste y con Holm (familia =", familia, ")\n")
print(holm_eventos %>%
        select(metodo, modelo, evento, principio, cambio_pct, p_valor, p_holm, signif, signif_holm, tipo_p),
      n = Inf, digits = 3)

############################################################
######## 2. EFECTO OBSERVADO / CONTRAFACTUAL A h MESES #####
############################################################

T1        = cfa$parametros_cf$T1
h_reporte = cfa$parametros_cf$h_reporte
horizontes = data.frame(indice = T1 + h_reporte - 1, meses_desde_T1 = h_reporte)

columnas_cf = c("principio", "metodo", "indice", "fecha", "observado", "contrafactual",
                "razon", "razon_li", "razon_ls", "cambio_pct", "cambio_pct_li", "cambio_pct_ls", "p_valor", "signif")

contrafactual_h = bind_rows(reg$cf_boot_reg[, columnas_cf],
                            its$cf_boot_its[, columnas_cf],
                            cfa$contrafact_df[, columnas_cf]) %>%
  filter(principio %in% lista_principio) %>%
  inner_join(horizontes, by = "indice") %>%
  mutate(modelo = "base")

grupos_cf = if (familia == "evento") c("metodo", "modelo", "meses_desde_T1") else c("metodo", "modelo")
holm_cf = aplica_holm(contrafactual_h, grupos_cf)
advierte_familias(holm_cf, grupos_cf)

cat("\nEfecto observado / contrafactual: p-valor bootstrap sin ajuste y con Holm (familia =", familia, ")\n")
print(holm_cf %>%
        select(metodo, meses_desde_T1, principio, cambio_pct, p_valor, p_holm, signif, signif_holm),
      n = Inf, digits = 3)

############################################################
######## RESUMEN ANTES / DESPUES ###########################
############################################################

resumen_holm = bind_rows(
  holm_eventos %>% group_by(metodo, modelo, prueba = evento) %>%
    summarise(m = sum(!is.na(p_valor)), signif_sin_ajuste = sum(signif_sin), signif_holm = sum(signif_ajust),
              .groups = "drop"),
  holm_cf %>% group_by(metodo, modelo, prueba = paste("contrafactual a", meses_desde_T1, "meses")) %>%
    summarise(m = sum(!is.na(p_valor)), signif_sin_ajuste = sum(signif_sin), signif_holm = sum(signif_ajust),
              .groups = "drop")) %>%
  mutate(pierden = signif_sin_ajuste - signif_holm)

cat("\nPrincipios significativos al", alfa, "antes y despues de Holm:\n")
print(resumen_holm, n = Inf)

write.csv(holm_eventos, "salidas/holm_eventos.csv",            row.names = FALSE)
write.csv(holm_cf,      "salidas/holm_contrafactual_h.csv",    row.names = FALSE)
write.csv(resumen_holm, "salidas/holm_resumen.csv",            row.names = FALSE)

parametros_holm = list(alfa = alfa, familia = familia, archivos = c(archivo_reg, archivo_its, archivo_cf))
save(holm_eventos, holm_cf, resumen_holm, parametros_holm, file = "salidas/correccion_holm.RData")

############################################################
######## GRAFICOS DE SIGNIFICANCIA CON HOLM ################
############################################################

# misma funcion grafico_signif de los otros scripts; el p-valor y las estrellas pasan a ser los de Holm
prepara_grafico = function(df) {
  df$p_valor_sin_ajuste = df$p_valor
  df$p_valor       = df$p_holm
  df$signif        = df$signif_holm
  df$significativo = factor(ifelse(df$signif_ajust, "Si", "No"), levels = c("No", "Si"))
  if (!"li" %in% names(df)) df$li = if ("razon_li" %in% names(df)) df$razon_li else 1 + df$cambio_pct_li / 100
  if (!"ls" %in% names(df)) df$ls = if ("razon_ls" %in% names(df)) df$razon_ls else 1 + df$cambio_pct_ls / 100
  df
}

nombre_corto = c(setNames("regresion", met_reg), setNames("arima", met_its), setNames("autoarima", met_cf))

if (graficar) {

  graficos_holm = list()

  for (met in unique(holm_eventos$metodo)) for (mod in c("base", "completa")) for (v in names(titulos)) {
    df = holm_eventos[holm_eventos$metodo == met & holm_eventos$modelo == mod & holm_eventos$evento == v, ]
    if (nrow(df) == 0 || all(is.na(df$razon))) next
    g = grafico_signif(prepara_grafico(df), paste(titulos[[v]], "- Holm"),
                       paste0(met, ". ", etiqueta_modelo[[mod]]),
                       eje_x = "Razon exp(b) con IC 95% (escala log); p-valor ajustado por Holm",
                       orden = lista_principio)
    graficos_holm[[paste(met, mod, v)]] = g
    guarda_gg(g, paste(nombre_corto[[met]], "-", titulos[[v]], "-", mod, "- holm"), dir_holm, ancho = 8,
              alto = 0.35 * length(lista_principio) + 2)
  }

  for (met in unique(holm_cf$metodo)) for (h in h_reporte) {
    df = holm_cf[holm_cf$metodo == met & holm_cf$meses_desde_T1 == h, ]
    if (nrow(df) == 0) next
    g = grafico_signif(prepara_grafico(df), paste("Efecto a", h, "meses desde T1 - Holm"),
                       paste0("Observado frente al contrafactual: ", met),
                       eje_x = "Razon observado / contrafactual con IC 95% bootstrap (escala log); p-valor de Holm",
                       orden = lista_principio)
    graficos_holm[[paste(met, h)]] = g
    guarda_gg(g, paste(nombre_corto[[met]], "- efecto a", h, "meses - holm"), dir_holm, ancho = 8,
              alto = 0.35 * length(lista_principio) + 2)
  }
}

cat("Tablas en salidas/holm_*.csv y salidas/correccion_holm.RData\n")
