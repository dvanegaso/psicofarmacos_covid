# para construir esta variable se necesita primero:

rm(list = ls())

# v0.2: Compilación resistente. Verificar bases anteriores.
# v0.1: Ni compila, solo se separó del archivo original

#    datos                               | scripts previos     |
# ---------------------------------------|---------------------|
# 1. miligramos vendidos por medicamento | lectura_SISMED.R
# 2. población                           | proyecciones_dane.R
# 3. DDD                                 | scraper_ATC_DDD.R


library(dplyr)
library(stringr)
library(tidyr)
library(tidytext)
library(readr)

setwd(dirname(rstudioapi::getSourceEditorContext()$path))

medicamentos_candidatos = read.csv("bases/medicamentos_candidatos.csv")[,2]

BASE_SISMED_DDD_DANE = read.csv("salidas/base_sismed_final.csv") %>%
  select(cum, 
         atc, 
         grupoatc,
         atc5,
         principioactivo,
         concentracion,
         registrosanitario = registrosanitario.x,
         año,
         mes,
         n_dias,
         unidadescomercial,
         unidadesinstitucional,
         activoporumd,
         umdporunidad,
         umd
         ) %>%
  mutate(
    activounidad = activoporumd * umdporunidad
  )

DDD = read.csv("diccionarios/DDD.csv", sep = ",", dec = ".") %>%
  select(atc = ATC_code, Name, DDD, U, via = Adm_R) %>%
  # en la tabla OMS la 2a vía de un mismo fármaco suele venir sin código ni nombre
  mutate(across(c(atc, Name), ~ na_if(str_trim(.x), ""))) %>%
  fill(atc, Name) %>%
  filter(U != "", U != "mmol") %>%
  mutate(
    DDD = ifelse(U == "g", DDD * 1000, DDD),
    U = "mg"
  ) %>%
  filter(Name %in% medicamentos_candidatos) %>%
  group_by(Name, via) %>%
  summarise(atc = first(atc), DDD = first(DDD), .groups = "drop")

# revisión: debe aparecer risperidone O = 5 y P = 2.7
DDD %>% filter(Name == "risperidone")

# vía según forma farmacéutica
BASE_SISMED_DDD_DANE = BASE_SISMED_DDD_DANE %>%
  mutate(via = case_when(
    str_detect(umd, "INYECT") ~ "P",
    str_detect(umd, "SUPOSITORIO|RECTAL") ~ "R",
    TRUE ~ "O"
  ))

BASE_SISMED_DDD_DANE = left_join(
  BASE_SISMED_DDD_DANE,
  DDD %>% select(atc, via, DDD),
  by = c("atc", "via")
)

# bind SISMED_DDD con PROYECCIONES DANE

proyec_dane = read.csv("diccionarios/proyecciones_dane_mensual.csv") %>% 
  select(
    indice,
    fecha,
    total_poblacional
    )

BASE_SISMED_DDD_DANE$indice = (BASE_SISMED_DDD_DANE$año %% 2017) * 12 + BASE_SISMED_DDD_DANE$mes

BASE_SISMED_DDD_DANE = left_join(BASE_SISMED_DDD_DANE, proyec_dane, by = "indice")

# construccion DHD

BASE_SISMED_DDD_DANE$unidadescomercial[BASE_SISMED_DDD_DANE$principioactivo == "diazepam"] = 0

BASE_SISMED_DDD_DANE = BASE_SISMED_DDD_DANE %>%
  replace_na( # limpieza de NA: se trata el no registro como 0
    list(unidadescomercial = 0, unidadesinstitucional = 0)
  ) %>%
  mutate(
    vendidos_total = unidadescomercial + unidadesinstitucional
  ) %>%
  mutate( # miligramos de principio activo
    mg_vendidos_total = vendidos_total * activounidad, 
    mg_vendidos_inst = unidadesinstitucional * activounidad,
    mg_vendidos_comm = unidadescomercial * activounidad
    )

write.csv(BASE_SISMED_DDD_DANE,"salidas/bases_unidas.csv")

rm(list = ls())

