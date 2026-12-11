# grafico unico para el poster: efectos de los eventos de la pandemia en ambos modelos
#   pulso de marzo de 2020 (solo ARIMA), pandemia fase 1, pandemia fase 2 y cambio de pendiente
#   filas: principios activos agrupados por grupo ATC; color: modelo; relleno: significativo tras Holm
#
# toma los mismos objetos que correccion_holm.R (eventos_reg y eventos_its) y aplica Holm por grupo ATC,
# contando la amitriptilina dentro de N06A como en el documento. no se reajusta ningun modelo
#
# salida: graficos poster/efectos_combinados.png (y .pdf)

rm(list = ls())

library(dplyr)
library(ggplot2)

# directorio del script en RStudio (desde Rscript se usa el directorio actual)
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))

############################################################
######################## PARAMETROS ########################
############################################################

archivo_reg = "salidas/modelos_regresion_NW.RData"
archivo_its = "salidas/modelos_arima_intervencion.RData"
archivo_respaldo = ".RData"  # si no estan los anteriores, se buscan reg y its en la sesion guardada

modelo_graf = "base"   # "base" (2017-2022) o "completa" (2017-2025)
alfa        = 0.05

# grupos ATC del documento (clonazepam se toma como ansiolitico)
grupo_atc = c(escitalopram = "N06A", fluoxetine = "N06A", sertraline = "N06A", vortioxetine = "N06A",
              alprazolam = "N05BA", clobazam = "N05BA", clonazepam = "N05BA", diazepam = "N05BA",
              lorazepam = "N05BA",
              zolpidem = "N05C", zopiclone = "N05C",
              olanzapine = "N05A", quetiapine = "N05A", risperidone = "N05A")
# principios que cuentan para el tamano de la familia aunque no se modelaron (amitriptilina)
extra_familia = c(N06A = 1)

nombres_grupo = c(N06A = "Antidepresivos (N06A)", N05BA = "Ansiolíticos (N05BA)",
                  N05C = "Hipnóticos (N05C)",     N05A  = "Antipsicóticos (N05A)")

nombres_principio = c(alprazolam = "Alprazolam", clobazam = "Clobazam", clonazepam = "Clonazepam",
                      diazepam = "Diazepam", escitalopram = "Escitalopram", fluoxetine = "Fluoxetina",
                      lorazepam = "Lorazepam", olanzapine = "Olanzapina", quetiapine = "Quetiapina",
                      risperidone = "Risperidona", sertraline = "Sertralina",
                      vortioxetine = "Vortioxetina", zolpidem = "Zolpidem", zopiclone = "Zopiclona")

titulos_evento = c(pulso_marzo = "Pulso\nmarzo 2020",
                   pandemia1   = "Confinamiento\nobligatorio",
                   pandemia2   = "Aislamiento\nselectivo",
                   rampa       = "Cambio de pendiente\n(por mes)")

colores_modelo = c("Regresión dinámica" = "#1B7A5A", "ARIMA con intervención" = "#D4762C")

# los IC muy anchos (p. ej. diazepam) se recortan a este rango de razon y se marcan con una flecha
razon_min = 0.2
razon_max = 8

dir_poster = "graficos poster"
ancho_cm   = 44   # ancho de una columna del poster del Simposio
alto_cm    = 40
tam_letra  = 26

dir.create(dir_poster, showWarnings = FALSE, recursive = TRUE)

############################################################
######################## CARGA #############################
############################################################

if (file.exists(archivo_reg) && file.exists(archivo_its)) {
  reg = new.env(); load(archivo_reg, envir = reg)
  its = new.env(); load(archivo_its, envir = its)
  eventos_reg = reg$eventos_reg
  eventos_its = its$eventos_its
} else {
  sesion = new.env(); suppressWarnings(load(archivo_respaldo, envir = sesion))
  if (!all(c("reg", "its") %in% ls(sesion)))
    stop("No se encontraron ", archivo_reg, " ni ", archivo_its,
         "; ejecute regresion_NW_bootstrap.R y series_interrumpidas_arima_bootstrap.R")
  eventos_reg = sesion$reg$eventos_reg
  eventos_its = sesion$its$eventos_its
}

############################################################
######################## HOLM POR GRUPO ATC ################
############################################################

holm_grupo = function(p, grupo) {
  m = sum(!is.na(p)) + ifelse(is.na(extra_familia[grupo]), 0, extra_familia[grupo])
  out = rep(NA_real_, length(p)); ok = !is.na(p)
  if (any(ok)) out[ok] = p.adjust(p[ok], method = "holm", n = m)
  out
}

eventos = bind_rows(
  eventos_reg %>% mutate(metodo = "Regresión dinámica"),
  eventos_its %>% mutate(metodo = "ARIMA con intervención")) %>%
  filter(evento %in% names(titulos_evento), principio %in% names(grupo_atc)) %>%
  mutate(grupo = unname(grupo_atc[principio])) %>%
  group_by(metodo, modelo, evento, grupo) %>%
  mutate(p_holm = holm_grupo(p_valor, grupo[1])) %>%
  ungroup()

# tabla de respaldo para redactar el poster
write.csv(eventos %>% select(metodo, modelo, evento, grupo, principio, cambio_pct,
                             cambio_pct_li, cambio_pct_ls, p_valor, p_holm, metodo_ic),
          file.path(dir_poster, "efectos_holm_grupo_atc.csv"), row.names = FALSE)

cat("\nEfectos significativos tras Holm por grupo ATC (modelo ", modelo_graf, "):\n", sep = "")
print(eventos %>% filter(modelo == modelo_graf, p_holm < alfa) %>%
        select(metodo, evento, principio, cambio_pct, p_valor, p_holm, metodo_ic) %>%
        arrange(evento, principio), n = Inf)

############################################################
######################## GRAFICO ###########################
############################################################

datos_graf = eventos %>%
  filter(modelo == modelo_graf, !is.na(razon)) %>%
  mutate(
    sig       = factor(ifelse(!is.na(p_holm) & p_holm < alfa, "Significativo tras Holm", "No significativo"),
                       levels = c("Significativo tras Holm", "No significativo")),
    metodo    = factor(metodo, levels = names(colores_modelo)),
    evento    = factor(titulos_evento[evento], levels = titulos_evento),
    grupo     = factor(nombres_grupo[grupo], levels = nombres_grupo),
    principio = factor(nombres_principio[principio], levels = rev(sort(nombres_principio))),
    corte_li  = li < razon_min,
    corte_ls  = ls > razon_max,
    li        = pmax(li, razon_min),
    ls        = pmin(ls, razon_max),
    empuje    = ifelse(metodo == "Regresión dinámica", 0.2, -0.2)
  )

# cortes en escala de razon con etiquetas en cambio porcentual
cortes_pct = function(lim) {
  if (lim[2] / lim[1] > 1.6) {
    b = c(0.25, 1, 4)                     # -75 %, 0 %, +300 % (-50 % y +100 % quedan como lineas guia)
  } else {
    b = 1 + pretty(100 * (lim - 1), n = 4) / 100
  }
  b[b > 0 & b >= lim[1] & b <= lim[2]]
}
guias_pct = function(lim) {
  if (lim[2] / lim[1] > 1.6) c(0.5, 2) else numeric(0)
}
etiqueta_pct = function(x) paste0(ifelse(x > 1, "+", ""), format(round(100 * (x - 1), 1), trim = TRUE), "%")

# el desplazamiento entre modelos se hace con position_nudge para no depender de la version de ggplot2
capa_metodo = function(m) {
  d = datos_graf[datos_graf$metodo == m, ]
  e = d$empuje[1]
  list(
    geom_errorbarh(data = d, aes(xmin = li, xmax = ls, colour = metodo, alpha = sig),
                   height = 0, linewidth = 1.1, position = position_nudge(y = e)),
    geom_point(data = d, aes(colour = metodo, shape = sig, alpha = sig),
               size = 4.2, stroke = 1.6, fill = "white", position = position_nudge(y = e)),
    # flechas en los IC recortados
    geom_point(data = d[d$corte_li, ], aes(x = li, colour = metodo, alpha = sig), shape = "<",
               size = 6, position = position_nudge(y = e), show.legend = FALSE),
    geom_point(data = d[d$corte_ls, ], aes(x = ls, colour = metodo, alpha = sig), shape = ">",
               size = 6, position = position_nudge(y = e), show.legend = FALSE)
  )
}

g_efectos = ggplot(datos_graf, aes(x = razon, y = principio)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.8) +
  lapply(names(colores_modelo), capa_metodo) +
  facet_grid(grupo ~ evento, scales = "free", space = "free_y",
             labeller = labeller(grupo = label_wrap_gen(16))) +
  scale_x_log10(breaks = cortes_pct, minor_breaks = guias_pct, labels = etiqueta_pct) +
  scale_colour_manual(values = colores_modelo, name = NULL) +
  scale_shape_manual(values = c("Significativo tras Holm" = 16, "No significativo" = 21), name = NULL) +
  scale_alpha_manual(values = c("Significativo tras Holm" = 1, "No significativo" = 0.45), guide = "none") +
  labs(x = "Cambio en DHD (%) con IC al 95 % (escala log)", y = NULL) +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = 16, alpha = 1)),
         shape  = guide_legend(order = 2)) +
  theme_minimal(base_size = tam_letra) +
  theme(legend.position    = "top",
        legend.box         = "vertical",
        legend.spacing.y   = unit(0, "pt"),
        legend.margin      = margin(0, 0, 0, 0),
        strip.text.x       = element_text(face = "bold", size = rel(0.85)),
        strip.text.y       = element_text(face = "bold", size = rel(0.75), angle = -90),
        strip.background   = element_rect(fill = "grey93", colour = NA),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.minor.x = element_line(colour = "grey92", linewidth = 0.5),
        panel.spacing.x    = unit(1.2, "lines"),
        panel.spacing.y    = unit(0.8, "lines"),
        axis.text.x        = element_text(size = rel(0.65)),
        axis.title.x       = element_text(size = rel(0.8), margin = margin(t = 10)))

ggsave(file.path(dir_poster, "efectos_combinados.png"), g_efectos,
       width = ancho_cm, height = alto_cm, units = "cm", dpi = 300, bg = "white")
ggsave(file.path(dir_poster, "efectos_combinados.pdf"), g_efectos,
       width = ancho_cm, height = alto_cm, units = "cm", device = cairo_pdf, bg = "white")

cat("Grafico en", file.path(dir_poster, "efectos_combinados.png"), "\n")