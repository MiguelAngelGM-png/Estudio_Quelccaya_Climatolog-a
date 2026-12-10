library(dplyr)
library(lubridate)
library(ggplot2)
library(readr)
library(tidyr)
library(car)
library(lmtest)
library(sandwich)
library(patchwork)
library(zoo)
library(effsize)
library(ggrepel)
library(trend)
library(flextable)

datos_modis <- read.csv("C:/Users/teros/OneDrive/Desktop/5TO CICLO/CLIMATO/RSTUDIO_QCYA/QIC_MOD10A2_8dias_v1 - QIC_MOD10A2_8dias_v1.csv")

datos_modis <- datos_modis %>%
  mutate(
    fecha = as.Date(date_start),
    SCA_km2 = n_snow * 0.25,
    TA_km2 = n_total * 0.25,
    year = year(fecha),
    month = month(fecha)
  ) %>%
  filter(n_total > 0)

modis_mensual <- datos_modis %>%
  group_by(year, month) %>%
  summarise(
    SCA_mean = mean(SCA_km2, na.rm = TRUE),
    TA_mean = mean(TA_km2, na.rm = TRUE),
    n_obs = n(), 
    .groups = 'drop'
  ) %>%
  mutate(fecha_mensual = as.Date(paste(year, month, "15", sep = "-")))

climatologia <- modis_mensual %>%
  group_by(month) %>%
  summarise(SCA_clim = mean(SCA_mean, na.rm = TRUE))

modis_anomalias <- modis_mensual %>%
  left_join(climatologia, by = "month") %>%
  mutate(SCA_anomalia = SCA_mean - SCA_clim)

url_oni <- "https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt"
oni <- read.table(url_oni, header = TRUE)

meses_map <- c("DJF"=1, "JFM"=2, "FMA"=3, "MAM"=4, "AMJ"=5, "MJJ"=6, 
               "JJA"=7, "JAS"=8, "ASO"=9, "SON"=10, "OND"=11, "NDJ"=12)
oni$month <- meses_map[oni$SEAS]
oni <- oni %>% rename(year = YR, ONI = ANOM) %>% select(year, month, ONI)

oni_m <- modis_anomalias %>%
  left_join(oni, by = c("year", "month")) %>%
  arrange(fecha_mensual) %>%
  filter(!is.na(ONI) & !is.na(SCA_anomalia))

oni_m <- oni_m %>%
  mutate(
    raw = case_when(
      ONI >= 0.5 ~ "El Niño",
      ONI <= -0.5 ~ "La Niña",
      TRUE ~ "Neutro"
    ),
    run_id = cumsum(raw != lag(raw, default = first(raw)))
  ) %>%
  group_by(run_id) %>%
  mutate(fase5 = ifelse(raw != "Neutro" & n() >= 5, raw, "Neutro")) %>%
  ungroup()

eventos <- oni_m %>%
  mutate(run2 = cumsum(fase5 != lag(fase5, default = first(fase5)))) %>%
  filter(fase5 != "Neutro") %>%
  group_by(run2, fase5) %>%
  summarise(inicio = min(fecha_mensual), fin = max(fecha_mensual), meses = n(), .groups = "drop")

datos_completos <- oni_m %>%
  select(-any_of(c("Fase_ENSO", "raw", "run_id"))) %>%
  rename(Fase_ENSO = fase5)

calcular_lag <- function(df, lag_meses) {
  df_lag <- df %>%
    arrange(fecha_mensual) %>%
    mutate(ONI_lag = lag(ONI, n = lag_meses))
  test <- cor.test(df_lag$ONI_lag, df_lag$SCA_anomalia, use = "complete.obs")
  return(data.frame(Lag = lag_meses, Correlation = test$estimate, p_value = test$p.value))
}

resultados_lags <- bind_rows(lapply(0:12, function(l) calcular_lag(datos_completos, l)))

df_plot <- datos_completos %>%
  mutate(sca_suav = rollmean(SCA_anomalia, k = 12, fill = NA, align = "center"))

runs <- df_plot %>%
  mutate(grp = cumsum(Fase_ENSO != lag(Fase_ENSO, default = first(Fase_ENSO)))) %>%
  group_by(grp, Fase_ENSO) %>%
  summarise(xmin = min(fecha_mensual), xmax = max(fecha_mensual), .groups = "drop") %>%
  filter(Fase_ENSO != "Neutro")

bandas <- geom_rect(data = runs, aes(xmin = xmin, xmax = xmax, fill = Fase_ENSO),
                    ymin = -Inf, ymax = Inf, alpha = 0.15, inherit.aes = FALSE)

p1 <- ggplot(df_plot, aes(fecha_mensual, ONI)) + bandas + geom_line() +
  geom_hline(yintercept = c(-0.5, 0.5), linetype = "dashed", colour = "grey40") +
  scale_fill_manual(values = c("El Niño" = "red", "La Niña" = "blue")) +
  labs(x = NULL, y = "ONI (°C)", fill = "Fase") + theme_minimal(base_size = 12)

p2 <- ggplot(df_plot, aes(fecha_mensual, SCA_anomalia)) + bandas +
  geom_line(colour = "grey60", linewidth = 0.3) +
  geom_line(aes(y = sca_suav), colour = "navy", linewidth = 0.9) +
  geom_hline(yintercept = 0) +
  scale_fill_manual(values = c("El Niño" = "red", "La Niña" = "blue")) +
  labs(x = "Año", y = "Anomalía de SCA (km²)") +
  theme_minimal(base_size = 12) + theme(legend.position = "none")

p_serie_mejorada <- p1 / p2 + plot_layout(heights = c(1, 1.3))
print(p_serie_mejorada)
ggsave("1_Serie_Temporal_ENSO_QIC.png", p_serie_mejorada, width = 9, height = 6)

p2_lags <- ggplot(resultados_lags, aes(x = Lag, y = Correlation)) +
  geom_bar(stat = "identity", fill = ifelse(resultados_lags$p_value < 0.05, "red", "grey")) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  theme_minimal() +
  labs(title = "Correlación Cruzada: ONI precede a SCA",
       x = "Desfase (meses)", y = "Coeficiente de Pearson (r)")
print(p2_lags)
ggsave("2_Correlograma_Lags.png", p2_lags, width = 6, height = 4)

composites <- datos_completos %>%
  group_by(Fase_ENSO) %>%
  summarise(
    SCA_Anomalia_Media = mean(SCA_anomalia, na.rm = TRUE),
    Error_Estandar = sd(SCA_anomalia, na.rm = TRUE) / sqrt(n())
  )

p3 <- ggplot(composites, aes(x = Fase_ENSO, y = SCA_Anomalia_Media, fill = Fase_ENSO)) +
  geom_bar(stat = "identity", color = "black") +
  geom_errorbar(aes(ymin = SCA_Anomalia_Media - Error_Estandar, 
                    ymax = SCA_Anomalia_Media + Error_Estandar), 
                width = 0.2) +
  scale_fill_manual(values = c("El Niño" = "red", "La Niña" = "blue", "Neutro" = "gray")) +
  theme_minimal() +
  labs(title = "Impacto de las Fases del ENSO en la Cobertura Nival de Quelccaya",
       x = "Fase del ENSO (según ONI)",
       y = "Anomalía Media del SCA (km²)") +
  theme(legend.position = "none")
print(p3)
ggsave("3_Composites_ENSO.png", p3, width = 6, height = 4)

era5 <- read.csv("C:/Users/teros/OneDrive/Desktop/5TO CICLO/CLIMATO/RSTUDIO_QCYA/QIC_ERA5Land_mensual.csv")

era5_clean <- era5 %>%
  mutate(
    fecha_mensual = ym(date), 
    year = year(fecha_mensual),
    month = month(fecha_mensual),
    Temp_C = temperature_2m - 273.15,
    Precip_mm = total_precipitation_sum * 1000
  ) %>%
  select(year, month, Temp_C, Precip_mm, fecha_mensual)

datos_finales <- datos_completos %>%
  left_join(era5_clean, by = c("year", "month")) %>%
  group_by(month) %>%
  mutate(Temp_Anomalia = Temp_C - mean(Temp_C, na.rm = TRUE)) %>%
  ungroup()

p4 <- ggplot(datos_finales, aes(x = Temp_Anomalia, y = SCA_anomalia)) +
  geom_point(alpha = 0.4, color = "darkred") +
  geom_smooth(method = "lm", color = "black", se = TRUE) +
  theme_minimal() +
  labs(
    title = "Relación entre la Anomalía de Temperatura y la Cobertura Nival",
    subtitle = "Quelccaya 2000-2024",
    x = "Anomalía de Temperatura (°C)",
    y = "Anomalía de SCA (km²)"
  )
print(p4)
ggsave("4_Temperatura_vs_Nieve_Total.png", p4, width = 6, height = 4)

datos_secos <- datos_finales %>% filter(month %in% c(5, 6, 7, 8, 9))
datos_humedos <- datos_finales %>% filter(month %in% c(10, 11, 12, 1, 2, 3, 4))

p5 <- ggplot(datos_secos, aes(x = Temp_Anomalia, y = SCA_anomalia)) +
  geom_point(alpha = 0.5, color = "darkred", size = 2) +
  geom_smooth(method = "lm", color = "black", fill = "gray80") +
  theme_minimal() +
  labs(
    title = "Impacto Térmico en la Cobertura Nival (Estación Seca)",
    subtitle = "Mayo - Septiembre (2000-2024)",
    x = "Anomalía de Temperatura (°C)",
    y = "Anomalía de SCA (km²)"
  )
print(p5)
ggsave("5_Temperatura_vs_Nieve_Seco.png", p5, width = 6, height = 4)

datos_robustos <- datos_finales %>%
  group_by(month) %>%
  mutate(Precip_Anomalia = Precip_mm - mean(Precip_mm, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(
    SCA_detrended = residuals(lm(SCA_anomalia ~ year, data = .)),
    Temp_detrended = residuals(lm(Temp_Anomalia ~ year, data = .))
  )

datos_secos_robustos <- datos_robustos %>%
  filter(month %in% c(5, 6, 7, 8, 9)) %>%
  arrange(year, month) %>% 
  mutate(ONI_lag3 = lag(ONI, n = 3))

modelo_multiple <- lm(SCA_detrended ~ Temp_detrended + Precip_Anomalia + ONI_lag3, data = datos_secos_robustos)

datos_humedos_robustos <- datos_robustos %>%
  filter(month %in% c(10, 11, 12, 1, 2, 3, 4)) %>%
  arrange(year, month) %>%
  mutate(ONI_lag3 = lag(ONI, n = 3))

modelo_humedo <- lm(SCA_detrended ~ Temp_detrended + Precip_Anomalia + ONI_lag3, data = datos_humedos_robustos)

modelo_oni_solo <- lm(SCA_detrended ~ ONI_lag3, data = datos_secos_robustos)
modelo_mediacion <- lm(Temp_detrended ~ ONI_lag3, data = datos_secos_robustos)
datos_finales$SCA_ratio <- datos_finales$SCA_mean / 46.4

lag_m <- 3

ev <- oni_m %>%
  mutate(run2 = cumsum(fase5 != lag(fase5, default = first(fase5)))) %>%
  filter(fase5 != "Neutro") %>%
  group_by(run2, fase5) %>%
  summarise(
    inicio = min(fecha_mensual), 
    fin = max(fecha_mensual), 
    meses = n(),
    year_inicio = year(min(fecha_mensual)),
    year_fin = year(max(fecha_mensual)),
    pico_oni = ifelse(first(fase5) == "El Niño", max(ONI), min(ONI)),
    .groups = "drop"
  )

sca_m <- datos_completos %>%
  select(fecha_mensual, SCA_anomalia) %>%
  mutate(m = floor_date(fecha_mensual, "month")) %>%
  rename(sca = SCA_anomalia)

ev$sca_evento <- sapply(seq_len(nrow(ev)), function(k) {
  a <- floor_date(ev$inicio[k] %m+% months(lag_m), "month")
  b <- floor_date(ev$fin[k]    %m+% months(lag_m), "month")
  mean(sca_m$sca[sca_m$m >= a & sca_m$m <= b], na.rm = TRUE)
})

set.seed(1)
obs  <- diff(tapply(ev$sca_evento, ev$fase5, mean))
perm <- replicate(10000, diff(tapply(ev$sca_evento, sample(ev$fase5), mean)))
p_perm <- mean(abs(perm) >= abs(obs))

set.seed(1)
nin <- ev$sca_evento[ev$fase5 == "La Niña"]
eln <- ev$sca_evento[ev$fase5 == "El Niño"]
bs <- replicate(10000, mean(sample(nin, replace = TRUE)) - mean(sample(eln, replace = TRUE)))
ic_boot <- quantile(bs, c(0.025, 0.975))

ev_plot <- ev %>%
  mutate(
    etiqueta = ifelse(fase5 == "El Niño" & pico_oni >= 1.5,
                      paste0(year_inicio, "/", substr(year_fin, 3, 4)), NA),
    fase_n = factor(fase5, 
                    levels = c("El Niño", "La Niña"),
                    labels = c(paste0("El Niño (n = ", sum(ev$fase5 == "El Niño"), ")"),
                               paste0("La Niña (n = ", sum(ev$fase5 == "La Niña"), ")")))
  )

p_eventos <- ggplot(ev_plot, aes(x = fase_n, y = sca_evento, fill = fase5)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", size = 0.6) +
  geom_boxplot(alpha = 0.4, width = 0.3, outlier.shape = NA, color = "grey30") +
  geom_jitter(width = 0.1, size = 2.5, alpha = 0.6, aes(color = fase5)) +
  geom_text_repel(aes(label = etiqueta), 
                  na.rm = TRUE, 
                  size = 3, 
                  nudge_x = 0.3, 
                  direction = "y",
                  segment.color = "grey60", 
                  segment.size = 0.5,
                  box.padding = 0.5,
                  max.overlaps = 20,
                  seed = 123) +
  scale_fill_manual(values = c("El Niño" = "#E41A1C", "La Niña" = "#377EB8")) +
  scale_color_manual(values = c("El Niño" = "#8B0000", "La Niña" = "#00008B")) +
  labs(
    title = "Anomalía Nival Media por Evento ENSO",
    subtitle = paste("Permutación p =", round(p_perm, 3),
                     "| IC 95% diferencia:", round(ic_boot[1], 2), "a", round(ic_boot[2], 2), "km²"),
    x = NULL, 
    y = "Anomalía media de SCA\npor evento (km²)"
  ) +
  theme_minimal(base_size = 12) + 
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 11, color = "grey30"),
    plot.margin = margin(t = 10, r = 20, b = 10, l = 20)
  )

print(p_eventos)
ggsave("8_Analisis_por_Evento.png", p_eventos, width = 8, height = 5, dpi = 300)

sca_anual <- datos_completos %>%
  group_by(year) %>%
  summarise(SCA_anual = mean(SCA_mean, na.rm = TRUE), .groups = 'drop')

mk_test <- mk.test(sca_anual$SCA_anual)
ts_slope <- sens.slope(sca_anual$SCA_anual)

tabla1 <- data.frame(
  "Métrica" = c("Pendiente de Theil-Sen", "p-valor (Mann-Kendall)", "Media histórica (2000-2024)"),
  "Valor" = c(
    paste(round(ts_slope$estimates, 3), "km²/año"),
    round(mk_test$p.value, 4),
    paste(round(mean(sca_anual$SCA_anual), 2), "km²")
  )
)

ft_tabla1 <- flextable(tabla1) %>%
  set_caption("Tabla 1. Tendencia y estadísticas descriptivas del SCA (MODIS) en el QIC (2000-2024).") %>%
  autofit()

print(ft_tabla1)

media_temp <- mean(datos_finales$Temp_C, na.rm = TRUE)
min_temp <- min(datos_finales$Temp_C, na.rm = TRUE)
max_temp <- max(datos_finales$Temp_C, na.rm = TRUE)
sd_temp <- sd(datos_finales$Temp_C, na.rm = TRUE)

media_precip <- mean(datos_finales$Precip_mm, na.rm = TRUE)
min_precip <- min(datos_finales$Precip_mm, na.rm = TRUE)
max_precip <- max(datos_finales$Precip_mm, na.rm = TRUE)
sd_precip <- sd(datos_finales$Precip_mm, na.rm = TRUE)

resumen_clima <- data.frame(
  Variable = c("Temperatura (ERA5-Land, °C)", "Precipitación (ERA5-Land, mm)"),
  Media = round(c(media_temp, media_precip), 2),
  Min = round(c(min_temp, min_precip), 2),
  Max = round(c(max_temp, max_precip), 2),
  SD = round(c(sd_temp, sd_precip), 2)
)

ft_tabla2 <- flextable(resumen_clima) %>%
  set_caption("Tabla 2. Estadísticas descriptivas de las variables climáticas locales (ERA5-Land) para el QIC (2000-2024).") %>%
  autofit()

print(ft_tabla2)

tabla_lags <- resultados_lags %>%
  mutate(
    Correlation = round(Correlation, 3),
    p_value = round(p_value, 4),
    Significativo = ifelse(p_value < 0.05, "Sí (*)", "No")
  ) %>%
  rename(
    "Desfase (meses)" = Lag,
    "Correlación (r)" = Correlation,
    "p-valor" = p_value,
    "Significancia (p<0.05)" = Significativo
  )

ft_tabla3 <- flextable(tabla_lags) %>%
  set_caption("Tabla 3. Correlaciones cruzadas y desfases temporales entre el ONI y las anomalías de SCA (2000-2024).") %>%
  autofit()

print(ft_tabla3)

save_as_image(ft_tabla1, path = "Tabla1_Tendencia.png")
save_as_image(ft_tabla2, path = "Tabla2_Clima.png")
save_as_image(ft_tabla3, path = "Tabla3_Lags.png")

hist_real <- datos_secos %>%
  group_by(Year = year) %>%
  summarise(SCA = mean(SCA_mean, na.rm = TRUE), .groups = "drop") %>%
  filter(Year >= 2000 & Year <= 2024)

ultimo_valor <- hist_real$SCA[hist_real$Year == 2024]

coef_temp <- -0.55
se_temp   <- 0.168
coef_inf  <- coef_temp - 1.96 * se_temp
coef_sup  <- coef_temp + 1.96 * se_temp

años_fut <- 2024:2100
escenarios <- data.frame(
  RCP = c("RCP2.6 (Bajo)", "RCP4.5 (Medio)", "RCP8.5 (Alto)"),
  dT  = c(1.6, 2.4, 4.0)
)

df_fut <- lapply(seq_len(nrow(escenarios)), function(i) {
  perdida_c <- coef_temp * escenarios$dT[i]
  perdida_i <- coef_inf  * escenarios$dT[i]
  perdida_s <- coef_sup  * escenarios$dT[i]
  
  data.frame(
    Year      = años_fut,
    SCA_media = seq(ultimo_valor, ultimo_valor + perdida_c, length.out = length(años_fut)),
    SCA_inf   = seq(ultimo_valor, ultimo_valor + perdida_i, length.out = length(años_fut)),
    SCA_sup   = seq(ultimo_valor, ultimo_valor + perdida_s, length.out = length(años_fut)),
    RCP       = escenarios$RCP[i]
  )
}) %>% bind_rows()

p_ipcc_style <- ggplot() +
  geom_ribbon(data = df_fut, aes(x = Year, ymin = SCA_inf, ymax = SCA_sup, fill = RCP), alpha = 0.22) +
  geom_line(data = df_fut, aes(x = Year, y = SCA_media, color = RCP), linewidth = 1.1) +
  geom_line(data = hist_real, aes(x = Year, y = SCA, color = "Observado (anual)"), linewidth = 0.9) +
  geom_point(data = hist_real, aes(x = Year, y = SCA, color = "Observado (anual)"), size = 1.8) +
  geom_vline(xintercept = 2024, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  scale_color_manual(
    name = NULL,
    breaks = c("Observado (anual)", "RCP2.6 (Bajo)", "RCP4.5 (Medio)", "RCP8.5 (Alto)"),
    values = c(
      "Observado (anual)" = "black",
      "RCP2.6 (Bajo)"     = "#2ca02c",
      "RCP4.5 (Medio)"    = "#ff7f0e",
      "RCP8.5 (Alto)"     = "#d62728"
    )
  ) +
  scale_fill_manual(
    values = c(
      "RCP2.6 (Bajo)"  = "#2ca02c",
      "RCP4.5 (Medio)" = "#ff7f0e",
      "RCP8.5 (Alto)"  = "#d62728"
    ),
    guide = "none"
  ) +
  scale_x_continuous(breaks = seq(2000, 2100, by = 20)) +
  scale_y_continuous(breaks = seq(38, 46, by = 2)) +
  coord_cartesian(xlim = c(2000, 2100), ylim = c(37.5, 46.5)) +
  labs(
    title = "Trayectorias de SCA del Quelccaya bajo Escenarios de Calentamiento",
    x = "Año",
    y = "Cobertura Nival Media (km²)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title       = element_text(face = "bold", size = 13, margin = margin(b = 10)),
    axis.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position  = "bottom",
    legend.text      = element_text(size = 10),
    plot.margin      = margin(t = 10, r = 15, b = 10, l = 10)
  ) +
  guides(
    color = guide_legend(
      override.aes = list(shape = c(16, NA, NA, NA))
    )
  )

print(p_ipcc_style)
ggsave("9_Trayectorias_Final.png", p_ipcc_style, width = 9, height = 5.5, dpi = 300, bg = "white")
print("9_Trayectorias_Final.png")
