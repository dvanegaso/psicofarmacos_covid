# cargar_paquetes.R
# Carga en la sesion todos los paquetes usados por los scripts del repositorio psicofarmacos_covid,
# instala los que falten y guarda la informacion de la sesion para el anexo de reproducibilidad.
#
# Uso: ejecutar desde la carpeta del repositorio, antes de cualquier otro script:
#   source("cargar_paquetes.R")

############################################################
######################## PAQUETES ##########################
############################################################

# paquetes cargados con library() o llamados con paquete:: en los scripts del repositorio
paquetes = c(
  # manejo de datos
  "dplyr", "tidyr", "tibble", "readr", "readxl", "stringr", "lubridate", "tidyverse", "tidytext",
  # web scraping de las DDD (scraper_ATC_DDD.R)
  "rvest", "xml2",
  # series de tiempo e imputacion
  "zoo", "tsibble", "forecast", "tseries", "imputeTS",
  # regresion, errores Newey-West y pruebas de supuestos
  "sandwich", "lmtest", "car", "nortest", "skedastic", "moments", "glmtoolbox",
  # graficos
  "ggplot2", "scales",
  # utilidades de RStudio (opcional: solo fija el directorio de trabajo)
  "rstudioapi"
)

# paquetes de versiones anteriores del codigo (regresion con errores ARMA por gls)
paquetes_historicos = c("nlme")

# paquetes base que no se instalan: parallel y stats

instalar_si_falta = function(p) {
  faltan = p[!vapply(p, requireNamespace, logical(1), quietly = TRUE)]
  if (length(faltan) > 0) {
    message("Instalando: ", paste(faltan, collapse = ", "))
    install.packages(faltan)
  }
  invisible(faltan)
}

instalar_si_falta(c(paquetes, paquetes_historicos))

# carga en el orden de la lista; tidyverse va despues de sus componentes para no repetir mensajes
invisible(lapply(c(paquetes, paquetes_historicos, "parallel"), function(p)
  suppressPackageStartupMessages(library(p, character.only = TRUE))))

############################################################
###################### REPRODUCIBILIDAD ####################
############################################################

# todos los scripts con bootstrap usan semilla = 2026 (set.seed(semilla)).
# con replicas en paralelo (mclapply con mc.set.seed = TRUE) los resultados solo son reproducibles
# si el generador es L'Ecuyer-CMRG; se fija aqui para que aplique a toda la sesion.
RNGkind("L'Ecuyer-CMRG")
set.seed(2026)

# informacion de la sesion: version de R, sistema operativo y version de cada paquete
dir.create("salidas", showWarnings = FALSE)
info = sessionInfo()
writeLines(capture.output(print(info)), "salidas/sessionInfo.txt")

versiones = data.frame(
  paquete = c(paquetes, paquetes_historicos),
  version = vapply(c(paquetes, paquetes_historicos),
                   function(p) as.character(utils::packageVersion(p)), character(1)),
  row.names = NULL
)
write.csv(versiones, "salidas/versiones_paquetes.csv", row.names = FALSE)

cat(R.version.string, "\n")
print(versiones)
