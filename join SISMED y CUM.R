
rm(list = ls())
# Lectura y selección de bases de datos.

# v 0.4: seleccion de variables necesarias y bases de datos de referencia

# | Referencias:                                 | Base tomada:  |
# | ---------------------------------------------|---------------|
# | Cantidades de principio activo y medicamento | FICHA         |
# | Cantidades de medicamentos vendidos por mes  | SISMED        |

# Consideraciones:
# - Se tomaron solamente medicamentos vendidos en tableta.
# - Se hizo join de las bases por variable CUM, ya que muestra varias presentaciones
# de medicamentos con distintas unidades.


# Se seleccionan los datos de la cohorte.

# Metodos para mg de cada medicamentos en otras unidades:

# 1. Cruzar base de datos CUM con SISMED: 6 de 26 medicamentos encontrados (informacion errónea).
# 2. Base de datos ficha.csv: No se conoce la veracidad de algunas unidades.

library(dplyr)
library(stringr)
library(tidyr)
library(tidytext)
library(readr)

setwd(dirname(rstudioapi::getSourceEditorContext()$path))

principios_activos = read.csv("bases/principios_activos.csv") # se cargan principios activos
medicamentos_candidatos = read.csv("bases/medicamentos_candidatos.csv", row.names = "X") # se cargan medicamentos candidatos

colnames(medicamentos_candidatos) = c("principioactivo", "ATC_code")

medicamentos_candidatos = medicamentos_candidatos[!is.na(medicamentos_candidatos$ATC_code),]

SISMED = list() # base completa.csv
FICHA = list()  # base ficha.csv

for (i in 1:5) {
  temp_FICHA = read.csv(
    paste0("bases/SISMED/",principios_activos[i,2],"_2026-10-26/ficha.csv"),
    dec = ".",
    sep = ",")
  temp_base = read.csv(
    paste0("bases/SISMED/",principios_activos[i,2],"_2026-10-26/completa.csv"),
    dec = ".",
    sep = ",")
  
  # guardado en la lista -------------------------
  SISMED[[i]] = temp_base
  FICHA[[i]] = temp_FICHA
  rm(temp_base, temp_FICHA)
}

################################################################################
########################## limpieza Base SISMED ################################
################################################################################

# normalización de variables 

# Base completa
SISMED = bind_rows(SISMED)

# valores particularmente altos a reportar

vortiox1 = (SISMED %>% filter(Descripción.ATC == "VORTIOXETINE") %>% group_by(Fecha) %>% summarise(sum(Unidades.Institucional, na.rm = T)))
vortiox2 = (SISMED %>% filter(Descripción.ATC == "VORTIOXETINE") %>% group_by(Fecha) %>% summarise(sum(Unidades.Comercial, na.rm = T)))

write.csv(file = "reportes/vortioxetina.csv", x = cbind(vortiox1, vortiox2))

reemplazo = list(
  'á' = 'a',
  'é' = 'e',
  'í' = 'i',
  'ó' = 'o',
  'ú' = 'u'
)

# Estandarización de nombres
names(SISMED) = SISMED %>% 
  names() %>%
  str_replace_all("\\.","") %>% 
  str_to_lower() %>% 
  str_replace_all(c('á' = 'a',
                    'é' = 'e',
                    'í' = 'i',
                    'ó' = 'o',
                    'ú' = 'u'))

# Fecha de expedición del medicamento

SISMED = SISMED %>% separate(fecha, into = c("año", "mes", "n_dias"), sep = "-")
# último día del mes correspondiente
SISMED$n_dias = lubridate::days_in_month(
  lubridate::make_date(SISMED$año, SISMED$mes, 1)
)
SISMED$año = as.numeric(SISMED$año)
SISMED$mes = as.numeric(SISMED$mes)

# filtrado de años: 2017 a 2025

SISMED = SISMED %>% filter(año > 2016, año < 2026)

# Estandarizacón de registro sanitario

SISMED = SISMED %>% mutate(principioactivo = str_to_lower(SISMED$principioactivo))

# se procede a revisar cuales datos contienen mediciones para todos los meses

for (u in 1:length(medicamentos_candidatos$principioactivo)) {
  print(medicamentos_candidatos$principioactivo[u])
  tabla = table(
    SISMED$mes[SISMED$principioactivo == medicamentos_candidatos$principioactivo[u]],
    SISMED$año[SISMED$principioactivo == medicamentos_candidatos$principioactivo[u]]
  )
  print(tabla)
  print(sum(tabla == 0))
}

# filtrado: principios activos dentro de los candidatos
SISMED = SISMED %>% 
  filter(
    atc %in% medicamentos_candidatos$ATC_code
    )

# Estandarización de Registro Sanitario 
SISMED = SISMED %>%
  mutate(
    registrosanitario = str_remove_all(registrosanitario, "\\s")
         )

# Selección de variables SISMED ------------------------------------------------

SISMED = SISMED %>% 
  select(
    cum,
    atc, 
    grupoatc, 
    principioactivo, 
    concentracion, 
    registrosanitario, 
    año, 
    mes, 
    n_dias, 
    unidadescomercial, 
    unidadesinstitucional
    )

reg_cum = SISMED %>% 
  select(cum) %>%
  group_by(cum) %>%
  summarise(n = n()) %>%
  arrange(desc(n))

################################################################################
############################ limpieza Base FICHA ###############################
################################################################################

FICHA = bind_rows(FICHA)

names(FICHA) = FICHA %>% 
  names() %>%
  str_replace_all("\\_","") %>% 
  str_to_lower() %>% 
  str_replace_all(c('á' = 'a',
                    'é' = 'e',
                    'í' = 'i',
                    'ó' = 'o',
                    'ú' = 'u')
                  )

FICHA = FICHA %>% 
  mutate(
    registrosanitario = str_remove_all(registrosanitario, "\\s")
    )

FICHA = FICHA %>%
  mutate(
    registrosanitario = str_remove_all(registrosanitario, "\\s")
  ) %>%
  filter(cum %in% reg_cum$cum) %>%
  select(
    cum,
    atc5,
    registrosanitario, 
    activoporumd, 
    umdporunidad, 
    unidadactivo, 
    umd, 
    producto
    )

FICHA$base = "vieja"
FICHA$unidadmedida = "mg"

min(FICHA$umdporunidad)

# correccion de unidades ficha


################################################################################
############################ limpieza Base CUM #################################
################################################################################

# CUM

CUM = read.csv(
  "bases/CÓDIGO_ÚNICO_DE_MEDICAMENTOS_VIGENTES_20261025.csv",
  sep = ",",
  dec = ",")

CUM$fechaactivo = as.Date(CUM$fechaactivo, format = "%d/%m/%y")

# normalizacion de nombres

CUM = CUM %>%
  mutate(
    cum = str_c(expediente, consecutivocum, sep = "-") # los expedientes importan
  ) %>%
  mutate(# normalizcion de nombres
    principioactivo = str_to_lower(principioactivo) 
    ) %>% 
  mutate(
    unidadmedida = str_replace_all(str_to_lower(unidadmedida), "\\.", "")
  ) %>%
  mutate(# normalizcion de nombres
    descripcionatc = str_to_lower(descripcionatc)
  )  %>% # filtrado de variables de interes
  select(
    cum = cum,
    atc5 = atc,
    registrosanitario,
    activoporumd = cantidad,
    umdporunidad = cantidadcum,
    unidadmedida,
    umd = formafarmaceutica,
    producto,
    fechaactivo
  ) %>% 
  group_by(cum) %>% 
  arrange(fechaactivo) %>%
  summarise(
    cum = first(cum),
    atc5 = first(atc5),
    registrosanitario = first(registrosanitario),
    activoporumd = first(activoporumd),
    umdporunidad = max(umdporunidad),
    unidadmedida = first(unidadmedida),
    umd = first(umd),
    producto = first(producto)
  )

CUM = CUM[CUM$umdporunidad > 0.5,]
  
min(CUM$umdporunidad)

CUM$base = "nueva"

# seleccion de nombres

# se necesita cum, atc5, registrosanitario, activoporumd, umdporunidad, umd, producto

# la base FICHA es la única con todos los datos, pero se va a actualizar con la información de CUM

CUM$umdporunidad = as.integer(CUM$umdporunidad) # deben ser unicamente unidades

FICHA = rows_update(FICHA, CUM, by = "cum", unmatched = "ignore")

################################################################################
############################## UNIÓN DE BASES ##################################
################################################################################

# se selecciona la base mas completa con medicamentos en tabletas

length(table(FICHA$cum))

# se verifican unidades

table(FICHA$unidadactivo)

# se procede cambiando unidades

FICHA$activoporumd[FICHA$unidadmedida == "g"] = FICHA$activoporumd[FICHA$unidadmedida == "g"] * 1000

# solamente la base FICHA cuenta con todos los registros conocidos

# se tendrán un total de 379 medicamentos (USANDO FICHA Y TABLETAS)

SISMED_final = left_join(SISMED, FICHA, by = "cum")

SISMED_final = SISMED_final %>%
  mutate(umd = str_replace(umd, "^TABLETA.*", "TABLETA")) # SOLO funciona cuando empiezan con tableta (todos eec)


table(FICHA$unidadactivo)


revision_manual = SISMED_final %>% filter(umd != "TABLETA" & umd != "CAPSULA" & base == "vieja")

lista_raros = names(table(revision_manual$cum))

# al parecer no es necesario filtrar ya que realicé un seguimiento
# SISMED_final = SISMED_final %>% filter_out(umd != c("TABLETA","CAPSULA") & base == "vieja")
# guardado
write.csv(SISMED_final, "salidas/base_sismed_final.csv")

min(SISMED_final$umdporunidad)

nrow(SISMED_final) == nrow(SISMED)

rm(list = ls())


