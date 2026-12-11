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
│   ├── principios_activos.csv
│   ├── PPED-AreaSexoEdadNac-1950-2017.xlsx   (requiere tomar antes solo el total de población entre 14 y 80 años)
│   ├── PPED-AreaSexoEdadNac-2018-2070.xlsx   (requiere tomar antes solo el total de población entre 14 y 80 años)
│   └── SISMED/
│       └── [código WHO del principio activo]_2026-10-26/
│           ├── completa.csv
│           └── ficha.csv
├── diccionarios/
│   ├── DDD.csv
│   └── proyecciones_dane_mensual.csv
├── reportes/                              (la crea el usuario; la usa join SISMED y CUM.R)
├── salidas/
├── graficos diagnosticos/
├── graficos significancia/
├── graficos comparacion predicciones/
├── graficos contrafactual bootstrap/
├── graficos poster/
├── Lista Principios DHD.RData
├── [scripts .R]
├── main.tex
├── Documento Final - Formato Artículo.pdf
├── Avance [fecha].pdf
└── README.md
```

## Cómo correr el código

Hay dos caminos:

- **Desde las bases crudas:** se corren los scripts de construcción de datos en el orden indicado y luego los de modelamiento. Este camino requiere las bases del SISMED, el CUM y el DANE, que no están en el repositorio.
- **Desde los datos agregados:** todos los scripts de modelamiento se pueden correr siempre que se tenga el archivo **`Lista Principios DHD.RData`**, que cuenta con todos los datos agregados: la serie mensual de $DHD_t$ de cada principio activo entre enero de 2017 y diciembre de 2025. Este archivo sí está en el repositorio, por lo que no es necesario tener las bases crudas ni correr los scripts de construcción de datos.

En el segundo camino, se corren primero los tres scripts de modelos, que leen directamente `Lista Principios DHD.RData`, y después los scripts de resultados, que leen los `.RData` que los primeros guardan en `salidas/`:

1. `cargar_paquetes.R` (opcional, instala y carga los paquetes).
2. `regresion_NW_bootstrap.R` → `salidas/modelos_regresion_NW.RData`.
3. `series_interrumpidas_arima_bootstrap.R` → `salidas/modelos_arima_intervencion.RData`.
4. `contrafactual_autoarima_bootstrap.R` → `salidas/modelos_contrafactual_autoarima.RData`.
5. En cualquier orden: `efectos_horizonte_contrafactual.R`, `correccion_holm.R`, `comparacion_predicciones_bootstrap.R`, `graficos_contrafactual_bootstrap.R` y `graficos_poster.R`.

Los scripts fijan el directorio de trabajo en la carpeta del repositorio con `rstudioapi`, por lo que deben abrirse desde RStudio o correrse con `Rscript` desde esa carpeta. Los scripts con *bootstrap* usan la semilla 2026 y $B = 1999$ réplicas, por lo que pueden tardar.

## Scripts

### Utilidades

- **`cargar_paquetes.R`**: instala los paquetes que falten, los carga y guarda la información de la sesión en `salidas/sessionInfo.txt`. Se usa para reproducir el entorno del anexo de reproducibilidad.
- **`funciones_comunes.R`**: funciones compartidas por los scripts de modelamiento (términos de Fourier, indicadoras de los eventos, pruebas diagnósticas y gráficos). No se corre solo; los demás scripts lo cargan con `source()`.

### Construcción de datos

Se corren en este orden. Solo son necesarios si se quiere reconstruir `Lista Principios DHD.RData` desde las bases crudas.

1. **`scraper_ATC_DDD.R`**: obtiene las DDD del índice ATC/DDD del Instituto Noruego de Salud Pública mediante *web scraping*, porque la página no ofrece un archivo de descarga. Salida: `diccionarios/DDD.csv`.
2. **`escritura_de_medicamentos.R`**: escribe los grupos ATC y los medicamentos candidatos que se buscan en la base SISMED, tomando como referencia la salida del scraper. Salidas: `bases/principios_activos.csv` y `bases/medicamentos_candidatos.csv`.
3. **`proyecciones_dane.R`**: toma las proyecciones y retroproyecciones del DANE de la población de 14 a 80 años y la interpola a meses con *splines* cúbicos. Salida: `diccionarios/proyecciones_dane_mensual.csv`.
4. **`join SISMED y CUM.R`**: une las bases SISMED y CUM por código CUM para pasar de unidades vendidas a miligramos de principio activo. Actualiza una base CUM construida previamente con los medicamentos de la base CUM gubernamental. Salida: `salidas/base_sismed_final.csv` (escribe además un reporte de la vortioxetina en `reportes/`).
5. **`union_bases.R`**: une la base SISMED-CUM con las proyecciones del DANE y las DDD. Salida: `salidas/bases_unidas.csv`.
6. **`DHD.R`**: construye la serie $DHD_t$ de cada principio activo, imputa los meses faltantes (diazepam y vortioxetina) y grafica las series. Salida: **`Lista Principios DHD.RData`**.

### Modelamiento

Estos scripts son los que sustentan los resultados del documento. Todos parten de `Lista Principios DHD.RData`, directamente o a través de los `.RData` de `salidas/`.

- **`regresion_NW_bootstrap.R`**: regresión segmentada sobre $\log(DHD_t)$ con términos de Fourier, errores estándar de Newey-West e intervalos *bootstrap*-$t$ con *bootstrap* *wild* dependiente. Estima las fases de la pandemia, el cambio de pendiente y el desabastecimiento, en el modelo base (2017 a 2022) y en la serie completa (2017 a 2025), y proyecta 2023 a 2025. Se usa como modelo principal del estudio.
- **`series_interrumpidas_arima_bootstrap.R`**: ARIMA con intervención (pulso de marzo de 2020, escalón acotado, escalón y rampa) con términos de Fourier e intervalos por *bootstrap* *wild* de las innovaciones. Se usa para validar los resultados de la regresión segmentada.
- **`contrafactual_autoarima_bootstrap.R`**: ajusta con `auto.arima` un modelo con los datos previos a marzo de 2020, elige el candidato por validación de origen móvil y pronostica el contrafactual sin pandemia con bandas *bootstrap*. Se usa para comparar lo observado con lo esperado sin pandemia.

### Resultados y gráficos

No reajustan ningún modelo: leen los `.RData` que guardan los tres scripts anteriores.

- **`efectos_horizonte_contrafactual.R`**: calcula la razón entre lo observado y el contrafactual a 6, 12 y 24 meses desde marzo de 2020 con los tres métodos, y la tabla de validación con RMSE y cobertura. Se usa para la figura de efectos por horizonte y la tabla de validación.
- **`correccion_holm.R`**: aplica la corrección de Holm por grupo ATC a los valores $p$ *bootstrap* de cada efecto (Benjamini-Hochberg solo como referencia). Se usa para la sección de comparaciones múltiples y los gráficos de `graficos significancia/holm/`.
- **`comparacion_predicciones_bootstrap.R`**: compara la regresión segmentada y el ARIMA con intervención frente a lo observado entre 2023 y 2025, con sus intervalos *bootstrap*. Se usa para la validación de las predicciones.
- **`graficos_contrafactual_bootstrap.R`**: grafica el contrafactual de `auto.arima` con su banda *bootstrap* sobre la serie observada. Se usa para la figura del contrafactual.
- **`graficos_poster.R`**: genera los gráficos del póster (efectos de ambos modelos tras Holm y panel de validación 2023 a 2025) en `graficos poster/`.

### Versiones anteriores

Se conservan como registro del desarrollo, pero **no se usan en el documento final**:

- **`series.R`** y **`arima_intervencion.R`**: primeras exploraciones de las series y del ARIMA con intervención. Leen `salidas/base_DHD_final.csv`, archivo que ya no produce `DHD.R`, por lo que no corren solo con `Lista Principios DHD.RData`.
- **`regresion_NW.R`**: regresión segmentada con Newey-West sin *bootstrap*.
- **`series_interrumpidas_arima.R`** y **`contrafactual_autoarima.R`**: versiones sin *bootstrap*. **Cuidado:** guardan en los mismos archivos de `salidas/` que sus versiones con *bootstrap* y las sobrescriben.
- **`comparacion_predicciones.R`**: comparación de predicciones con intervalos asintóticos, reemplazada por `comparacion_predicciones_bootstrap.R`.
- **`figuras_poster.R`**: primera versión del gráfico de efectos del póster, incluida en `graficos_poster.R`.

### Archivos de datos y documento

- **`Lista Principios DHD.RData`**: no es un script. Contiene la lista de series mensuales de $DHD_t$ por principio activo, con todos los datos agregados necesarios para el modelamiento.
- **`main.tex`**: contiene el texto en LaTeX hasta la fecha del commit. Compile el archivo en la carpeta del repositorio. Las rutas de figuras apuntan a las carpetas de gráficos.
- **`Documento Final - Formato Artículo.pdf`** y **`Avance [fecha].pdf`**: documento compilado a la fecha de cada archivo.

## Carpetas

- **`bases/`**: bases crudas de SISMED, CUM, proyecciones del DANE y medicamentos candidatos.
- **`diccionarios/`**: base DDD y proyecciones mensuales de población.
- **`salidas/`**: archivos `.RData` de los modelos, tablas `.csv` de resultados y bases intermedias. Todo es salida directa del código.
- **`graficos diagnosticos/`**: diagnósticos de los modelos con *bootstrap*.
- **`graficos significancia/`**: gráficos de intervalos verticales por efecto, por horizonte y tras la corrección de Holm.
- **`graficos comparacion predicciones/`**: predicciones de 2023 a 2025 de ambos modelos frente a lo observado.
- **`graficos contrafactual bootstrap/`**: contrafactual de `auto.arima` con su banda *bootstrap*.
- **`graficos poster/`**: gráficos del póster.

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
- **`README.md`**: actualización del archivo a las fechas 28/11/2026 y 11/12/2026.

Los demás scripts no usaron inteligencia artificial.
El autor revisó todo el código generado o depurado con inteligencia artificial.
