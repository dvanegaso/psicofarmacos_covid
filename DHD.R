# analisis de series temporales

rm(list = ls())

library(dplyr)
library(stringr)
library(tidyr)
library(tidytext)
library(readr)
library(tsibble)
library(lubridate)
library(zoo)

# v1.1: Imputación de datos faltantes.
# v1.0: Código probado y listo.
# v0.3: adicion de indicadoras para analiss
# v0.2: verificacion de la base con otros scripts
# v0.1: cargado y graficacion

# para 

setwd(dirname(rstudioapi::getSourceEditorContext()$path))

datos = read.csv("salidas/bases_unidas.csv")

# indicadoras necesarias  |  intervalo temporal
# ----------------------- # ------------------------------------------
# pandemia1:              |  confinamiento de marzo a septiembre
# pandemia2:              |  pendientes posteriores a septiembre 2020
# desabastecimiento:      |  no identificado, no incorporado

datos$fecha = as.Date(datos$fecha)

# distribución mensual de ventas de psicofarmacos

principio = list()
meses = list()

lista_principio = names(table(datos$principioactivo))

datos$mg_vendidos_comm[datos$principioactivo == "diazepam"] = 0

for (i in 1:length(lista_principio)) {
  
  # serializacion de datos (sumando principio activo mensual)
  
  princ_temp = datos %>%
    filter(
      principioactivo == lista_principio[i]
    ) %>%
    select(
      principioactivo, # agrupamiento
      indice,          # mes de la cohorte
      # variables de interes --------------
      mg_vendidos_total,       
      mg_vendidos_inst,
      mg_vendidos_comm,
      total_poblacional,
      n_dias,
      DDD,
      mes, 
      fecha,
    )  %>%
    mutate(indice = as.integer(indice)) %>%
    group_by(indice) %>% 
    summarise(
      DHDt = sum(mg_vendidos_total / DDD) / (first(total_poblacional) * first(n_dias)) * 1000,
      DHDi = sum(mg_vendidos_inst  / DDD) / (first(total_poblacional) * first(n_dias)) * 1000,
      DHDc = sum(mg_vendidos_comm  / DDD) / (first(total_poblacional) * first(n_dias)) * 1000,
      mes = as.integer(first(mes)),
      fecha = first(fecha)
    ) %>%
    as_tsibble(index = indice, regular = T) %>%
    mutate(
      pandemia1 = as.numeric(as.logical(fecha > "2020-02-01" & fecha < "2020-09-01")), 
      pandemia2 = as.numeric(as.logical(fecha > "2020-08-01")), 
      desabastecimiento = as.numeric(as.logical(fecha > "2023-02-01" & fecha < "2023-12-01")),
    )
  
  # control de datos faltantes
  
  if(as.logical(has_gaps(princ_temp))){
    cat("Gaps detectados en ", i, "\n")
    
    princ_temp = princ_temp %>% fill_gaps()
  }
  ts.plot(princ_temp[,2], main = lista_principio[i])
  principio[[i]] = princ_temp 
}

names(principio) = lista_principio

# imputacion

imputar_spline <- function(d, inicio = as.Date("2017-01-01")) {
  n <- nrow(d)
  d$imputado <- is.na(d$DHDi) | is.na(d$DHDc)
  
  # Completa fecha y mes desde el índice
  d$fecha <- as.Date("2017-01-01") %m+% months(d$indice - 1)
  d$mes   <- month(d$fecha)
  
  # Copia indicadoras desde la fila anterior
  for (v in c("pandemia1", "pandemia2", "desabastecimiento")) {
    d[[v]] <- na.locf(d[[v]], na.rm = FALSE)
  }
  
  # Spline en escala log para DHDi y DHDc
  for (v in c("DHDi", "DHDc")) {
    d[[v]] <- exp(na.spline(log(d[[v]]), x = seq_len(n), na.rm = FALSE))
  }
  
  # Recalcula DHDt solo donde falta
  d$DHDt <- ifelse(is.na(d$DHDt), d$DHDi + d$DHDc, d$DHDt)
  d
}

# guardado de datos NA

diazepam_faltantes = which(is.na(principio$diazepam$DHDt))
vortioxetine_faltantes = which(is.na(principio$vortioxetine$DHDt))

# adicion de terminos faltantes
principio$diazepam = imputar_spline(principio$diazepam)
principio$vortioxetine = imputar_spline(principio$vortioxetine)

# diazepam: imputacion por nulidad

principio$diazepam[diazepam_faltantes,"DHDt"] = min(principio$diazepam[,c("DHDt")], na.rm = T) / 2 # este solamente considera venta institucional

principio$vortioxetine[vortioxetine_faltantes,c("DHDt", "DHDi", "DHDc")] = min(principio$vortioxetine[,c("DHDt", "DHDi", "DHDc")], na.rm = T) / 2

# vortiozetine: imputacion por nulidad



save(principio, file = "Lista Principios DHD.RData")

# =====================================================================
# GRÁFICOS EXPLORATORIOS: 14 principios activos en paneles de 7 x 2
# =====================================================================
# 1. DHD total            2. DHD total en escala log
# 3. ACF de log(DHD)      4. Periodograma de log(DHD)
# ACF y periodograma se calculan sobre log(DHD) porque el modelo
# principal está en escala log.

library(ggplot2)

dir.create("salidas/graficos", showWarnings = FALSE, recursive = TRUE)

# base larga: una fila por principio activo y mes ---------------------

series_largas = bind_rows(
  lapply(principio, as_tibble),
  .id = "principioactivo"
) %>%
  mutate(
    fecha    = as.Date("2017-01-01") %m+% months(indice - 1),
    imputado = coalesce(imputado, FALSE)
  ) %>%
  arrange(principioactivo, indice)

n_princ = n_distinct(series_largas$principioactivo)
if (n_princ != 14) {
  warning("Se esperaban 14 principios activos y hay ", n_princ,
          "; la grilla 7x2 quedará incompleta o se desbordará.")
}

# elementos comunes ---------------------------------------------------

tema_paneles = theme_minimal(base_size = 9) +
  theme(
    strip.text       = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold")
  )

# ymin_rect: -Inf en escala lineal; 0 en escala log (log10(0) = -Inf,
# mientras que log10(-Inf) da NaN y la franja desaparece)
capa_pandemia_f = function(ymin_rect = -Inf) list(
  annotate("rect",
           xmin = as.Date("2020-03-01"), xmax = as.Date("2020-09-01"),
           ymin = ymin_rect, ymax = Inf, fill = "grey70", alpha = 0.3),
  geom_vline(xintercept = as.Date("2020-09-01"),
             linetype = "dashed", linewidth = 0.3)
)
capa_pandemia     = capa_pandemia_f(-Inf)
capa_pandemia_log = capa_pandemia_f(0)

nota_series = paste("Sombreado: aislamiento obligatorio (mar-ago 2020).",
                    "Línea punteada: inicio de la fase 2 (sep 2020).",
                    "Puntos rojos: meses imputados.")

guardar_panel = function(grafico, archivo) {
  print(grafico)
  ggsave(file.path("salidas/graficos", archivo), grafico,
         width = 8, height = 14, dpi = 300, bg = "white")
}

# 1. DHD total --------------------------------------------------------

g_dhd = ggplot(series_largas, aes(fecha, DHDt)) +
  capa_pandemia +
  geom_line(linewidth = 0.4) +
  geom_point(data = filter(series_largas, imputado),
             colour = "firebrick", size = 0.9) +
  facet_wrap(~ principioactivo, ncol = 2, nrow = 7, scales = "free_y") +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  labs(x = NULL, y = "DHD total",
       title = "Consumo mensual por principio activo",
       caption = nota_series) +
  tema_paneles

guardar_panel(g_dhd, "01_DHD_total.png")

# 2. DHD total en escala log ------------------------------------------

series_pos = filter(series_largas, DHDt > 0)

g_dhd_log = ggplot(series_pos, aes(fecha, DHDt)) +
  capa_pandemia_log +
  geom_line(linewidth = 0.4) +
  geom_point(data = filter(series_pos, imputado),
             colour = "firebrick", size = 0.9) +
  facet_wrap(~ principioactivo, ncol = 2, nrow = 7, scales = "free_y") +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  scale_y_log10() +
  labs(x = NULL, y = "DHD total (escala log)",
       title = "Consumo mensual por principio activo, escala logarítmica",
       caption = nota_series) +
  tema_paneles

guardar_panel(g_dhd_log, "02_DHD_total_log.png")

# 3. ACF de log(DHD) --------------------------------------------------

lag_max = 36

acf_df = series_largas %>%
  group_by(principioactivo) %>%
  group_modify(~ {
    x = log(ifelse(.x$DHDt > 0, .x$DHDt, NA))
    a = acf(x, lag.max = lag_max, plot = FALSE, na.action = na.pass)
    tibble(
      lag = as.numeric(a$lag)[-1],      # se omite el rezago 0
      acf = as.numeric(a$acf)[-1],
      ic  = qnorm(0.975) / sqrt(sum(!is.na(x)))
    )
  }) %>%
  ungroup()

g_acf = ggplot(acf_df, aes(lag, acf)) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_hline(aes(yintercept =  ic), linetype = "dashed",
             colour = "steelblue", linewidth = 0.3) +
  geom_hline(aes(yintercept = -ic), linetype = "dashed",
             colour = "steelblue", linewidth = 0.3) +
  geom_segment(aes(xend = lag, yend = 0), linewidth = 0.5) +
  facet_wrap(~ principioactivo, ncol = 2, nrow = 7) +
  scale_x_continuous(breaks = seq(0, lag_max, by = 12)) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(x = "Rezago (meses)", y = "ACF",
       title = "Autocorrelación de log(DHD) por principio activo",
       caption = "Líneas azules: banda de ±1,96/√n.") +
  tema_paneles

guardar_panel(g_acf, "03_ACF_log_DHD.png")

# 4. Periodograma de log(DHD) -----------------------------------------
# Serie con frecuencia 12: el eje x queda en ciclos por año
# (1 = ciclo anual, 2 = semestral, ...). Se quita la tendencia lineal
# para que no domine las frecuencias bajas.

pgram_df = series_largas %>%
  group_by(principioactivo) %>%
  group_modify(~ {
    x = log(ifelse(.x$DHDt > 0, .x$DHDt, NA))
    x = na.trim(na.approx(x, na.rm = FALSE))   # por si queda algún hueco
    p = spec.pgram(ts(as.numeric(x), frequency = 12),
                   taper = 0, detrend = TRUE, plot = FALSE)
    tibble(frecuencia = p$freq, espectro = p$spec)
  }) %>%
  ungroup()

g_pgram = ggplot(pgram_df, aes(frecuencia, espectro)) +
  geom_vline(xintercept = 1:6, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 1, colour = "firebrick",
             linetype = "dashed", linewidth = 0.4) +
  geom_line(linewidth = 0.4) +
  facet_wrap(~ principioactivo, ncol = 2, nrow = 7, scales = "free_y") +
  scale_x_continuous(breaks = 0:6) +
  scale_y_log10() +
  labs(x = "Frecuencia (ciclos por año)", y = "Espectro (escala log)",
       title = "Periodograma de log(DHD) sin tendencia lineal",
       caption = "Línea roja: frecuencia anual (estacionalidad de 12 meses).") +
  tema_paneles

guardar_panel(g_pgram, "04_periodograma_log_DHD.png")

# 5. Mapas de calor año x mes -----------------------------------------
# El color muestra el DHD de cada mes relativo a la media de su propio
# principio activo (100 % = la media), para que todos los paneles
# compartan escala. La escala se acota entre los percentiles 2 y 98:
# los meses por fuera de ese rango (p. ej. vortioxetina nov-2025) toman
# el color extremo en lugar de aplanar el resto del mapa.
# Se generan tres mapas: total, comercial e institucional.

meses_es = c("Ene", "Feb", "Mar", "Abr", "May", "Jun",
             "Jul", "Ago", "Sep", "Oct", "Nov", "Dic")

prob_acotar = c(0.02, 0.98)

mapa_calor = function(variable, nombre_canal, archivo) {
  
  df = series_largas %>%
    filter(!is.na(.data[[variable]])) %>%
    mutate(
      anio    = year(fecha),
      mes_lab = factor(month(fecha), levels = 1:12, labels = meses_es)
    ) %>%
    group_by(principioactivo) %>%
    mutate(relativo = .data[[variable]] / mean(.data[[variable]])) %>%
    ungroup() %>%
    mutate(relativo = ifelse(is.finite(relativo), relativo, NA))
  
  lim = quantile(df$relativo, prob_acotar, na.rm = TRUE)
  
  g = ggplot(df, aes(anio, mes_lab, fill = relativo)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    # meses del aislamiento obligatorio con borde rojo
    geom_tile(data = filter(df, pandemia1 == 1),
              fill = NA, colour = "firebrick", linewidth = 0.5) +
    # meses imputados marcados con una x
    geom_point(data = filter(df, imputado),
               shape = 4, size = 0.8, colour = "grey20") +
    facet_wrap(~ principioactivo, ncol = 2, nrow = 7) +
    scale_fill_distiller(palette = "Blues", direction = 1,
                         limits = lim,
                         oob = scales::squish,
                         labels = scales::percent,
                         na.value = "grey85",
                         name = "DHD relativo\na la media") +
    scale_x_continuous(breaks = seq(min(df$anio), max(df$anio), by = 2),
                       expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = "Año", y = "Mes",
         title = paste0("Mapa de calor del consumo mensual por principio activo (",
                        nombre_canal, ")"),
         caption = paste0("Borde rojo: aislamiento obligatorio (mar-ago 2020). ",
                          "x: mes imputado. Escala acotada entre los percentiles ",
                          prob_acotar[1] * 100, " y ", prob_acotar[2] * 100,
                          "; los valores por fuera toman el color extremo.")) +
    tema_paneles +
    theme(panel.grid = element_blank(),
          axis.text.y = element_text(size = 6),
          legend.key.height = unit(1.2, "cm"))
  
  guardar_panel(g, archivo)
  invisible(g)
}

g_calor_total = mapa_calor("DHDt", "total",         "05a_mapa_calor_total.png")
g_calor_comm  = mapa_calor("DHDc", "comercial",     "05b_mapa_calor_comercial.png")
g_calor_inst  = mapa_calor("DHDi", "institucional", "05c_mapa_calor_institucional.png")


rm(list = ls())
