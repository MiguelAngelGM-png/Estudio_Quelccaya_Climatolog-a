# Estudio_Quelccaya_Climatolog-a
# Influencia del ENSO y el clima local en la cobertura nival del casquete glaciar Quelccaya, Perú (2000-2024)

Repositorio con los códigos en **Google Earth Engine (GEE)** para la extracción de datos satelitales y climáticos, y en **R (RStudio)** para el análisis estadístico y visualización.
## Flujo de trabajo y reproducibilidad

### Paso 1: Extracción de datos satelitales y climáticos (Google Earth Engine)
Ejecutar el script `01_extraccion_datos_GEE.js` en el Code Editor de Google Earth Engine para obtener las series del periodo 2000–2024:
* **Cobertura nival (`MODIS/061/MOD10A2`):** Conteo de píxeles válidos (`n_total`) y píxeles con presencia de nieve (`n_snow`, código `200`) dentro del perímetro del casquete glaciar Quelccaya (resolución de 500 m, compuestos de 8 días). *Nota: antes de ejecutar, verificar la ruta (`PATH`) hacia el polígono o Asset público del área de estudio.*
* **Clima local (`ECMWF/ERA5_LAND/MONTHLY_AGGR`):** Extracción mensual de temperatura del aire a 2 m (`temperature_2m`, en K) y precipitación total acumulada (`total_precipitation_sum`, en m) en el punto representativo del glaciar (`13.93° S, 70.83° O`).

Al ejecutar las dos tareas en la pestaña **Tasks** de GEE se exportan los archivos `QIC_MOD10A2_8dias_v1.csv` y `QIC_ERA5Land_mensual.csv`.

### Paso 2: Procesamiento estadístico y visualización (RStudio)
Ejecutar el script de análisis en R utilizando los archivos CSV exportados en el paso anterior (incluidos en la carpeta `datos/`) junto con la serie mensual del Índice Oceánico de El Niño (ONI) de la NOAA para reproducir el cálculo de anomalías, pruebas estadísticas, tablas y figuras del manuscrito.

## ¿Qué realiza este código (código_final_modis.R)?

Este script en **R** automatiza el análisis hidroclimático de la **cobertura nival (*Snow Cover Area*, SCA)** del Campo de Hielo Quelccaya (Andes del sur del Perú) frente al fenómeno **El Niño-Oscilación del Sur (ENSO)** y variables meteorológicas locales entre **2000 y 2024**, además de proyectar su evolución hasta el año **2100**.

En concreto, el flujo ejecuta cuatro procesos principales:
- **Integración de datos:** Combina observaciones satelitales cada 8 días (MODIS), reanálisis climático mensual (ERA5-Land) y el índice oceánico ONI descargado en tiempo real desde la NOAA.
- **Aislamiento de anomalías:** Elimina el ciclo estacional y las tendencias lineales de largo plazo para evaluar la variabilidad interanual pura.
- **Modelado e inferencia estadística:** Cuantifica desfases temporales (*lags*), evalúa el rol mediador de la temperatura local y aplica pruebas no paramétricas (permutación, *bootstrap*, Mann-Kendall y Theil-Sen).
- **Visualización y simulación:** Exporta 7 gráficos y 3 tablas resumen en formato PNG.

---

## Fundamentos Científicos

- **Teledetección óptica (MODIS MOD10A2):** Utiliza el compuesto de 8 días de nieve a 500 m de resolución espacial, convirtiendo directamente los píxeles clasificados en superficie física (1 píxel = 0.25 km²).
- **Criterio operacional ENSO (NOAA CPC):** Define fases de *El Niño* y *La Niña* únicamente cuando el índice ONI alcanza o supera el umbral de ±0.5 °C durante al menos 5 trimestres móviles consecutivos.
- **Estacionalidad y teleconexiones andinas:** Diferencia entre la estación seca (mayo–septiembre, altamente sensible al balance térmico superficial) y la estación húmeda (octubre–abril), considerando el retardo físico (*lag*) entre las anomalías del Pacífico y la respuesta en los Andes.
- **Robustez frente a no-estacionariedad:** Remueve tendencias seculares (*detrending*) antes de ajustar regresiones múltiples para evitar correlaciones espurias y emplea remuestreo libre de supuestos de normalidad para evaluar eventos ENSO individuales.

---

## Metodología Resumida

1. **Procesamiento Satelital (MODIS):** A partir de `QIC_MOD10A2_8dias_v1.csv`, filtra escenas válidas (`n_total > 0`), convierte el conteo de píxeles a área (`SCA = n_snow × 0.25 km²`), promedia los datos mensualmente y resta la climatología histórica (2000–2024) para obtener la anomalía mensual (`SCA_anomalia`).
2. **Clasificación de Eventos ENSO (Índice ONI):** Descarga el registro oficial `oni.ascii.txt` de NOAA CPC, asigna cada trimestre a su mes central y agrupa rachas consecutivas (≥ 5 meses) con ONI ≥ +0.5 °C (**El Niño**) o ONI ≤ -0.5 °C (**La Niña**), extrayendo duración e intensidad pico de cada episodio.
3. **Desfases Temporales y Compuestos:** Calcula la correlación cruzada de Pearson (r) para desfases de 0 a 12 meses entre el ONI y las anomalías de SCA, aplica una media móvil de 12 meses y estima anomalías medias por fase (± error estándar).
4. **Clima Local (ERA5-Land) y Estacionalidad:** Convierte temperatura a 2 m (°C) y precipitación (mm) desde `QIC_ERA5Land_mensual.csv`, calcula sus anomalías mensuales y evalúa regresiones lineales entre temperatura y cobertura nival para todo el año y para la estación seca (mayo–septiembre).
5. **Regresión Robusta y Mediación Térmica:** Extrae residuales sin tendencia lineal (`SCA_detrended` y `Temp_detrended`), ajusta modelos múltiples incorporando el ONI con 3 meses de desfase (`SCA_detrended ~ Temp_detrended + Precip_Anomalia + ONI_lag3`) y evalúa modelos univariados de mediación térmica.
6. **Inferencia No Paramétrica por Evento:** Evalúa el impacto medio de cada evento ENSO sobre la nieve con un desfase de 3 meses (`lag_m = 3`), aplicando una prueba de permutación (10 000 iteraciones) e intervalos de confianza *bootstrap* al 95 %.
7. **Tendencias y Proyecciones (2024–2100):** Estima la significancia y tasa de cambio histórica anual mediante las pruebas de **Mann-Kendall** y **Theil-Sen**. Finalmente, proyecta trayectorias lineales desde la línea base observada en 2024 hasta 2100 bajo los escenarios **RCP2.6** (+1.6 °C), **RCP4.5** (+2.4 °C) y **RCP8.5** (+4.0 °C), usando una sensibilidad térmica empírica de -0.55 ± 0.168 km²/°C (IC 95 %).

---

## Salidas Generadas

- **Gráficos:** `1_Serie_Temporal_ENSO_QIC.png`, `2_Correlograma_Lags.png`, `3_Composites_ENSO.png`, `4_Temperatura_vs_Nieve_Total.png`, `5_Temperatura_vs_Nieve_Seco.png`, `8_Analisis_por_Evento.png` y `9_Trayectorias_Final.png`.
- **Tablas:** `Tabla1_Tendencia.png` (Mann-Kendall y Theil-Sen), `Tabla2_Clima.png` (estadísticos ERA5-Land) y `Tabla3_Lags.png` (correlaciones por desfase).

---

## Paquetes

```r
install.packages(c(
  "dplyr", "lubridate", "ggplot2", "readr", "tidyr",
  "car", "lmtest", "sandwich", "patchwork", "zoo",
  "effsize", "ggrepel", "trend", "flextable", "webshot2"
))
