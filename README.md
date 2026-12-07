# Consumo de psicofármacos en Colombia durante la pandemia de COVID-19

## Introducción

Este repositorio contiene el código del trabajo de grado.
El trabajo analiza el consumo de psicofármacos en Colombia durante la pandemia de COVID-19.
El consumo se mide en dosis diarias definidas por 1.000 habitantes por día ($DHD_t$).

El repositorio **no incluye las bases de datos**.
Las bases tienen derechos de autoría de sus respectivas fuentes.

## Estructura del repositorio

```text
├── bases/
│   ├── CÓDIGO_ÚNICO_DE_MEDICAMENTOS_VIGENTES_20261025.csv
│   ├── medicamentos_candidatos.csv
│   ├── PPED-AreaNac-1950-2017.xlsx
│   ├── PPED-AreaSexoEdadNac-2018-2070.xlsx
│   ├── principios_activos.csv
│   └── SISMED/[bases de datos suministradas por principio activo]
|       └── CÓDIGO_ÚNICO_DE_MEDICAMENTOS_VIGENTES_20261025.csv
|       └── medicamentos_candidatos.csv
|       └── PPED-AreaSexoEdadNac-1950-2017.xlsx (Requiere modificación previa tomando únicamente el total de población entre 14 y 80 años)
|       └── PPED-AreaSexoEdadNac-2018-2070.xlsx (Requiere modificación previa tomando únicamente el total de población entre 14 y 80 años)
|       └── principios_activos.csv
│   └── SISMED/
│       └── [codigo WHO de principio activo]_2026-10-26/
│           ├── completa.csv
│           └── ficha.csv
├── diccionarios/
│   ├── DDD.csv
│   └── proyecciones_dane_mensual.csv
├── salidas/
├── graficos diagnosticos/
├── graficos significancia/
├── graficos comparacion predicciones/
├── scraper_ATC_DDD.R
├── escritura_de_medicamentos.R
├── proyecciones_dane.R
├── join SISMED y CUM.R
├── union_bases.R
├── DHD.R
├── regresion_NW_bootstrap.R
├── series_interrumpidas_arima_bootstrap.R
├── contrafactual_autoarima_bootstrap.R
├── comparacion_predicciones_bootstrap.R
├── Lista Principios DHD.RData
├── main.tex
├── Avance [fecha].pdf
└── README.md
```

## Scripts

### Construcción de datos

Ejecute los scripts en este orden:

1. **`scraper_ATC_DDD.R`**: obtiene las DDD del índice ATC/DDD del Instituto Noruego de Salud Pública.
2. **`escritura_de_medicamentos.R`**: escribe los medicamentos para buscar en la base SISMED. Toma como referencia la salida del scraper.
3. **`proyecciones_dane.R`**: toma las proyecciones y retroproyecciones del DANE. Interpola la población a meses.
4. **`join SISMED y CUM.R`**: une las bases SISMED y CUM. Actualiza una base CUM construida previamente. Incorpora medicamentos registrados en la base CUM gubernamental.
5. **`union_bases.R`**: une la base SISMED-CUM, las proyecciones del DANE y la base DDD del scraper.
6. **`DHD.R`**: construye la $DHD_t$ de cada principio activo.

### Modelamiento

Los scripts con `bootstrap` en el nombre calculan intervalos de confianza por bootstrap.
El nombre de cada script describe su modelo:

- **`regresion_NW_bootstrap.R`**: regresión segmentada con errores estándar Newey-West.
- **`series_interrumpidas_arima_bootstrap.R`**: series interrumpidas con modelos ARIMA.
- **`contrafactual_autoarima_bootstrap.R`**: contrafactual con `auto.arima`.
- **`comparacion_predicciones_bootstrap.R`**: comparación de predicciones entre modelos.

### Archivos de datos y documento

- **`Lista Principios DHD.RData`**: no es un script. Contiene la lista de series mensuales de $DHD_t$ por principio activo.
- **`main.tex`**: contiene el texto en LaTeX hasta la fecha del commit. Compile el archivo en la carpeta del repositorio. Las rutas de figuras apuntan a las carpetas de gráficos. El archivo tiene errores básicos de Overleaf.
- **`Avance [fecha].pdf`**: contiene el documento compilado a la fecha del archivo.

## Carpetas

- **`bases/`**: bases crudas de SISMED, CUM, proyecciones del DANE y medicamentos candidatos.
- **`diccionarios/`**: base DDD y proyecciones mensuales de población. La base CUM aún no está en esta carpeta.
- **`salidas/`**: archivos `.RData` de los modelos y bases de datos sin procesar. Las bases son salidas directas del código.
- **`graficos diagnosticos/`**: diagnósticos de los modelos con bootstrap.
- **`graficos significancia/`**: gráficos de intervalos verticales.
- **`graficos comparacion predicciones/`**: intervalos de confianza de varios modelos superpuestos con la serie predicha.

## Bases de datos

El proyecto usa estas bases:

- [Proyecciones poblacionales del DANE](https://www.dane.gov.co/index.php/estadisticas-por-tema/demografia-y-poblacion/proyecciones-de-poblacion).
- [Retroproyecciones poblacionales del DANE](https://www.dane.gov.co/index.php/estadisticas-por-tema/demografia-y-poblacion/proyecciones-de-poblacion).
- [Código Único de Medicamentos Vigentes](https://www.datos.gov.co/Salud-y-Protecci-n-Social/C-DIGO-NICO-DE-MEDICAMENTOS-VIGENTES/i7cb-raxc/about_data).
- [Índice ATC/DDD de la OMS](https://atcddd.fhi.no/atc_ddd_index/).
- Base SISMED. No tiene descarga directa.

## Principios activos

El estudio toma estos grupos ATC:

- N05A
- N05B
- N05C
- N06A
- N03AE01

Los medicamentos candidatos son:

*Antidepresivos*
- sertraline
- fluoxetine
- escitalopram
- trazodone (no disponible)
- vortioxetine
- amitriptyline (no disponible)

*Ansiolíticos benzodiazepínicos*
- alprazolam
- lorazepam
- diazepam
- clobazam

*Hipnóticos y sedantes*
- zolpidem
- zopiclone

*Antipsicóticos*
- quetiapine
- risperidone
- olanzapine

*Control*
- losartan (no disponible)
- statin (no disponible)

*Sensibilidad*
- clonazepam

## Limpieza de las bases

El procedimiento de extracción es:

1. Identificar en SISMED los medicamentos vendidos por mes entre 2017 y 2025.
2. Seleccionar medicamentos con principio activo candidato.
3. Seleccionar medicamentos en tabletas. Algunos registros CUM están vencidos o no permiten rastrear la cantidad de principio activo.
4. Revisar la concentración de principio activo de cada medicamento entre la base CUM y bases previas.
5. Unir las bases con `left_join()` por código CUM. Un registro INVIMA puede tener varias presentaciones.

## Construcción de la variable de interés

La variable $DHD_t$ se calcula así:

$$
DHD_t = \left[ \frac{mg\ vendidos_t / DDD}{población_t \times días\ del\ mes_t} \right] \times 1000
$$

Las fuentes de cada componente son:

- SISMED: unidades vendidas.
- CUM: miligramos de principio activo por unidad.
- ATC/DDD: dosis diaria definida.
- DANE: población mensual.

## Declaración de uso de inteligencia artificial

El proyecto usó inteligencia artificial en estas tareas:

- **`scraper_ATC_DDD.R`**: depuración del código.
- **`proyecciones_dane.R`**: construcción y depuración de la interpolación mensual.
- **Scripts con `bootstrap`**: depuración del código. Incorporación del bootstrap en intervalos de confianza de regresores y series. Incorporación de los términos de Fourier.
- **`main.tex`**: creación de las tablas. El resto del texto no usó inteligencia artificial.
- **`README.md`**: Actualización del archivo a la fecha 28/11/2026.

Los demás scripts no usaron inteligencia artificial.
El autor revisó todo el código generado o depurado con inteligencia artificial.
