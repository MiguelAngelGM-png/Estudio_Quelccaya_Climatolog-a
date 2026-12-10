# ==============================================================================
# Dinámica de la cobertura nival (SCA) en el casquete glaciar Quelccaya (QIC)
# y su relación con el ENSO y el clima local (2000–2024)
# ==============================================================================

library(dplyr)
library(tidyr)
library(lubridate)
library(ggplot2)
library(trend)
library(patchwork)

# 1. CARGA Y PREPROCESAMIENTO DE DATOS -----------------------------------------

# 1.1 Cobertura de nieve MODIS (MOD10A2, compuestos de 8 días, píxel = 0.25 km²)
modis_raw <- read.csv("datos/QIC_MOD10A2_8dias_v1.csv") %>%
  mutate(
    fecha = as.Date(date_start),
    Year = year(fecha),
    Month = month(fecha),
    SCA_km2 = n_snow * 0.25
  ) %>%
  filter(Year >= 2000 & Year <= 2024)

sca_mensual <- modis_raw %>%
  group_by(Year, Month) %>%
  summarise(SCA = mean(SCA_km2, na.rm = TRUE), .groups = "drop")

# 1.2 Reanálisis climático ERA5-Land (conversión de K a °C y de m a mm)
era5_mensual <- read.csv("datos/QIC_ERA5Land_mensual.csv") %>%
  mutate(
    Year = as.integer(substr(date, 1, 4)),
    Month = as.integer(substr(date, 6, 7)),
    Temp_C = temperature_2m - 273.15,
    Precip_mm = total_precipitation_sum * 1000
  ) %>%
  filter(Year >= 2000 & Year <= 2024) %>%
  select(Year, Month, Temp_C, Precip_mm)

# 1.3 Índice Oceánico de El Niño (ONI - NOAA)
oni_url <- "https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt"
oni_raw <- read.table(oni_url, header = TRUE, stringsAsFactors = FALSE)

mapa_meses <- c(
  DJF = 1, JFM = 2, FMA = 3, MAM = 4, AMJ = 5, MJJ = 6,
  JJA = 7, JAS = 8, ASO = 9, SON = 10, OND = 11, NDJ = 12
)

oni_mensual <- oni_raw %>%
  mutate(
    Year = as.integer(YR),
    Month = unname(mapa_meses[SEAS]),
    ONI = as.numeric(ANOM)
  ) %>%
  filter(!is.na(Month)) %>%
  arrange(Year, Month)

# Clasificación de eventos ENSO (criterio NOAA: >= 5 trimestres móviles >= |0.5| °C)
clasificar_enso <- function(x) {
  cond <- ifelse(x >= 0.5, "El Niño", ifelse(x <= -0.5, "La Niña", "Neutro"))
  r <- rle(cond)
  fase <- rep("Neutro", length(x))
  evento_id <- rep(NA_integer_, length(x))
  idx <- 1
  ev_counter <- 0
  for (i in seq_along(r$lengths)) {
    len <- r$lengths[i]
    val <- r$values[i]
    if (val %in% c("El Niño", "La Niña") && len >= 5) {
      ev_counter <- ev_counter + 1
      fase[idx:(idx + len - 1)] <- val
      evento_id[idx:(idx + len - 1)] <- ev_counter
    }
    idx <- idx + len
  }
  data.frame(Fase = fase, Evento_ID = evento_id)
}

enso_clasif <- clasificar_enso(oni_mensual$ONI)
oni_mensual <- bind_cols(oni_mensual, enso_clasif) %>%
  filter(Year >= 2000 & Year <= 2024) %>%
  select(Year, Month, ONI, Fase, Evento_ID)

# 1.4 Integración de base mensual, climatología, anomalías y detrending lineal
df <- era5_mensual %>%
  left_join(sca_mensual, by = c("Year", "Month")) %>%
  left_join(oni_mensual, by = c("Year", "Month")) %>%
  arrange(Year, Month) %>%
  mutate(
    Fecha = as.Date(sprintf("%04d-%02d-01", Year, Month)),
    t_idx = row_number(),
    Estacion = ifelse(Month %in% 5:9, "Seca", "Húmeda")
  )

climatologia <- df %>%
  group_by(Month) %>%
  summarise(
    clim_SCA = mean(SCA, na.rm = TRUE),
    clim_Temp = mean(Temp_C, na.rm = TRUE),
    clim_Precip = mean(Precip_mm, na.rm = TRUE),
    .groups = "drop"
  )

df <- df %>%
  left_join(climatologia, by = "Month") %>%
  mutate(
    anom_SCA = SCA - clim_SCA,
    anom_Temp = Temp_C - clim_Temp,
    anom_Precip = Precip_mm - clim_Precip,
    anom_SCA_detrend = resid(lm(anom_SCA ~ t_idx, na.action = na.exclude)),
    anom_Temp_detrend = resid(lm(anom_Temp ~ t_idx, na.action = na.exclude)),
    ONI_lag3 = lag(ONI, 3)
  )

# 2. TENDENCIAS Y ESTADÍSTICAS DESCRIPTIVAS (TABLAS 1 Y 2) ---------------------

# 2.1 Serie anual completa y serie de estación seca (mayo-septiembre)
serie_anual <- df %>%
  group_by(Year) %>%
  summarise(SCA = mean(SCA, na.rm = TRUE), .groups = "drop")

hist_real <- df %>%
  filter(Month %in% 5:9) %>%
  group_by(Year) %>%
  summarise(SCA = mean(SCA, na.rm = TRUE), .groups = "drop")

mk_anual <- mk.test(as.numeric(serie_anual$SCA))
sen_anual <- sens.slope(as.numeric(serie_anual$SCA))

mk_seca <- mk.test(as.numeric(hist_real$SCA))
sen_seca <- sens.slope(as.numeric(hist_real$SCA))

tabla1 <- data.frame(
  Metrica = c(
    "Pendiente de Theil-Sen (serie anual)",
    "p-valor Mann-Kendall (serie anual)",
    "Pendiente de Theil-Sen (estación seca, May-Sep)",
    "p-valor Mann-Kendall (estación seca, May-Sep)",
    "Media histórica anual (2000-2024)"
  ),
  Valor = c(
    round(sen_anual$estimates, 3),
    round(mk_anual$p.value, 4),
    round(sen_seca$estimates, 3),
    round(mk_seca$p.value, 4),
    round(mean(serie_anual$SCA, na.rm = TRUE), 2)
  )
)
print(tabla1)

# 2.2 Estadísticas descriptivas ERA5-Land (Tabla 2)
tabla2 <- data.frame(
  Variable = c("Temperatura (ERA5-Land, °C)", "Precipitación (ERA5-Land, mm)"),
  Media = round(c(mean(df$Temp_C), mean(df$Precip_mm)), 2),
  Min = round(c(min(df$Temp_C), min(df$Precip_mm)), 2),
  Max = round(c(max(df$Temp_C), max(df$Precip_mm)), 2),
  SD = round(c(sd(df$Temp_C), sd(df$Precip_mm)), 2)
)
print(tabla2)

# 3. CORRELACIÓN CRUZADA Y COMPARACIÓN POR FASES DEL ENSO ----------------------

# 3.1 Correlaciones cruzadas ONI -> anom_SCA_detrend (desfases 0 a 12 meses)
lags_df <- lapply(0:12, function(k) {
  test <- cor.test(lag(df$ONI, k), df$anom_SCA_detrend, use = "complete.obs")
  data.frame(Lag = k, r = unname(test$estimate), p = test$p.value)
}) %>% bind_rows() %>%
  mutate(Signif = ifelse(p < 0.05, "p < 0.05", "No significativo"))

print(lags_df)

# 3.2 Prueba de permutación a nivel de evento (rezago de 3 meses, 10 000 iter.)
eventos_df <- df %>%
  mutate(
    Fase_lag3 = lag(Fase, 3),
    Evento_lag3 = lag(Evento_ID, 3)
  ) %>%
  filter(Fase_lag3 %in% c("El Niño", "La Niña"), !is.na(Evento_lag3)) %>%
  group_by(Evento_lag3, Fase_lag3) %>%
  summarise(anom_media = mean(anom_SCA_detrend, na.rm = TRUE), .groups = "drop")

obs_diff <- mean(eventos_df$anom_media[eventos_df$Fase_lag3 == "El Niño"]) -
  mean(eventos_df$anom_media[eventos_df$Fase_lag3 == "La Niña"])

set.seed(123)
perm_diffs <- replicate(10000, {
  shuffled <- sample(eventos_df$Fase_lag3)
  mean(eventos_df$anom_media[shuffled == "El Niño"]) -
    mean(eventos_df$anom_media[shuffled == "La Niña"])
})
p_perm <- mean(abs(perm_diffs) >= abs(obs_diff))
cat("Prueba de permutación entre eventos ENSO (p-valor):", round(p_perm, 4), "\n")

# 4. REGRESIÓN LINEAL MÚLTIPLE ESTACIONAL (TABLA 3) ----------------------------

mod_seca <- lm(anom_SCA_detrend ~ anom_Temp_detrend + anom_Precip + ONI_lag3,
               data = filter(df, Estacion == "Seca"))
mod_humeda <- lm(anom_SCA_detrend ~ anom_Temp_detrend + anom_Precip + ONI_lag3,
                 data = filter(df, Estacion == "Húmeda"))

summary(mod_seca)
summary(mod_humeda)

# 5. PROYECCIONES DE SENSIBILIDAD TÉRMICA HACIA 2100 (FIGURA 6) ----------------

sca_2024 <- hist_real$SCA[hist_real$Year == 2024]
sens_beta <- coef(mod_seca)["anom_Temp_detrend"]
sens_ci <- confint(mod_seca)["anom_Temp_detrend", ]
sens_se <- (sens_ci[2] - sens_ci[1]) / (2 * 1.96)

anios_proj <- 2024:2100
frac_tiempo <- (anios_proj - 2024) / (2100 - 2024)

escenarios <- data.frame(
  Escenario = c("RCP2.6 (Bajo)", "RCP4.5 (Medio)", "RCP8.5 (Alto)"),
  dT_2100 = c(1.6, 2.4, 4.0)
)

proy_df <- escenarios %>%
  crossing(Year = anios_proj) %>%
  mutate(
    frac = (Year - 2024) / (2100 - 2024),
    dT = dT_2100 * frac,
    SCA_central = sca_2024 + sens_beta * dT,
    SCA_inf = sca_2024 + (sens_beta - 1.96 * sens_se) * dT,
    SCA_sup = sca_2024 + (sens_beta + 1.96 * sens_se) * dT
  )

# 6. GENERACIÓN DE FIGURAS DEL ARTÍCULO (FIGURAS 1 A 6) ------------------------

dir.create("figuras", showWarnings = FALSE)

# Figura 1: Serie temporal ONI y anomalía de SCA
p1_top <- ggplot(df, aes(x = Fecha, y = ONI)) +
  geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey40") +
  geom_line(color = "black", linewidth = 0.5) +
  labs(y = "ONI (°C)", x = NULL) +
  theme_minimal()

p1_bot <- ggplot(df, aes(x = Fecha, y = anom_SCA)) +
  geom_hline(yintercept = 0, color = "black") +
  geom_line(color = "grey60", linewidth = 0.4) +
  geom_smooth(method = "loess", span = 0.1, se = FALSE, color = "#001f5c", linewidth = 0.9) +
  labs(y = "Anomalía de SCA (km²)", x = "Año") +
  theme_minimal()

fig1 <- p1_top / p1_bot
ggsave("figuras/Figura_1_Serie_ONI_SCA.png", fig1, width = 8, height = 4.5, dpi = 300)

# Figura 2: Correlograma cruzado ONI -> SCA
fig2 <- ggplot(lags_df, aes(x = Lag, y = r, fill = Signif)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("p < 0.05" = "red", "No significativo" = "grey70")) +
  labs(
    title = "Correlación Cruzada: ONI precede a SCA",
    x = "Desfase (meses)",
    y = "Coeficiente de Pearson (r)",
    fill = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")
ggsave("figuras/Figura_2_Correlacion_Cruzada.png", fig2, width = 7, height = 3.8, dpi = 300)

# Figura 3: Anomalía media mensual del SCA según fase del ENSO
resumen_fases <- df %>%
  group_by(Fase) %>%
  summarise(
    media = mean(anom_SCA_detrend, na.rm = TRUE),
    se = sd(anom_SCA_detrend, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(Fase = factor(Fase, levels = c("El Niño", "La Niña", "Neutro")))

fig3 <- ggplot(resumen_fases, aes(x = Fase, y = media, fill = Fase)) +
  geom_col(width = 0.6, color = "black") +
  geom_errorbar(aes(ymin = media - 1.96 * se, ymax = media + 1.96 * se), width = 0.2) +
  scale_fill_manual(values = c("El Niño" = "red", "La Niña" = "blue", "Neutro" = "grey70")) +
  labs(
    title = "Impacto de las Fases del ENSO en la Cobertura Nival de Quelccaya",
    x = "Fase del ENSO (según ONI)",
    y = "Anomalía Media del SCA (km²)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
ggsave("figuras/Figura_3_Fases_ENSO.png", fig3, width = 7, height = 3.8, dpi = 300)

# Figura 4: Sensibilidad térmica en estación seca
df_seca <- filter(df, Estacion == "Seca")
fig4 <- ggplot(df_seca, aes(x = anom_Temp_detrend, y = anom_SCA_detrend)) +
  geom_point(fill = "firebrick", color = "black", shape = 21, alpha = 0.7) +
  geom_smooth(method = "lm", color = "black", fill = "grey80") +
  labs(
    title = "Impacto Térmico en la Cobertura Nival (Estación Seca)",
    subtitle = "Mayo - Septiembre (2000-2024) | r = -0.44, p < 0.001",
    x = "Anomalía de Temperatura (°C)",
    y = "Anomalía de SCA (km²)"
  ) +
  theme_minimal()
ggsave("figuras/Figura_4_Temperatura_Seca.png", fig4, width = 7, height = 3.8, dpi = 300)

# Figura 5: Relación precipitación vs. SCA en estación seca
fig5 <- ggplot(df_seca, aes(x = anom_Precip, y = anom_SCA_detrend)) +
  geom_point(fill = "steelblue", color = "black", shape = 21, alpha = 0.7) +
  geom_smooth(method = "lm", color = "black", fill = "grey80") +
  labs(
    title = "Relación entre Precipitación y Cobertura Nival (Estación Seca)",
    subtitle = "Mayo - Septiembre (2000-2024) | p = 0.348 (No significativo)",
    x = "Anomalía de Precipitación (mm)",
    y = "Anomalía de SCA (km²)"
  ) +
  theme_minimal()
ggsave("figuras/Figura_5_Precipitacion_Seca.png", fig5, width = 7, height = 3.8, dpi = 300)

# Figura 6: Trayectorias ilustrativas bajo escenarios RCP (2024-2100)
fig6 <- ggplot() +
  geom_line(data = hist_real, aes(x = Year, y = SCA), color = "black", linewidth = 0.8) +
  geom_point(data = hist_real, aes(x = Year, y = SCA), color = "black", size = 1.8) +
  geom_vline(xintercept = 2024, linetype = "dashed", color = "grey50") +
  geom_ribbon(data = proy_df, aes(x = Year, ymin = SCA_inf, ymax = SCA_sup, fill = Escenario), alpha = 0.2) +
  geom_line(data = proy_df, aes(x = Year, y = SCA_central, color = Escenario), linewidth = 1) +
  scale_color_manual(values = c("RCP2.6 (Bajo)" = "#2ca02c", "RCP4.5 (Medio)" = "#ff7f0e", "RCP8.5 (Alto)" = "#d62728")) +
  scale_fill_manual(values = c("RCP2.6 (Bajo)" = "#2ca02c", "RCP4.5 (Medio)" = "#ff7f0e", "RCP8.5 (Alto)" = "#d62728")) +
  labs(
    title = "Trayectorias de SCA del Quelccaya bajo Escenarios de Calentamiento",
    x = "Año",
    y = "Cobertura Nival Media (km²)",
    color = NULL,
    fill = NULL
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")
ggsave("figuras/Figura_6_Proyecciones_RCP.png", fig6, width = 8, height = 4.5, dpi = 300)
