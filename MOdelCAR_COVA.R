# ======================================================================
# Demanda hídrica Bogotá — Script R (sin Shiny)
# Equivalente conceptual de tu app.R:
# - Lee consumo por localidad (mensual)
# - Lee shapefile (opcional, para mapas)
# - Lee xreg (opcional)
# - Construye series ciudad y por localidad
# - STL (mensual) y serie anual (prom mensual por año)
# - Modelos: ARIMA/ETS/SNaive; ARIMAX si xreg disponible
# - Exporta forecast a CSV
# ======================================================================

# -----------------------------
# 1) Paquetes
# -----------------------------
packages <- c("sf","dplyr","tidyr","lubridate","readr","stringr",
              "ggplot2","scales","forecast")
invisible(lapply(packages, function(p){
  if(!requireNamespace(p, quietly=TRUE)) install.packages(p)
}))
invisible(lapply(packages, library, character.only=TRUE))

# -----------------------------
# 2) Rutas
# -----------------------------
path_shp    <- "data/Loca.shp"
path_consumo <- "data/consumo_localidad_clean.csv"
path_activ   <- "data/indicadores_actividad.csv"

# -----------------------------
# 3) Cargar datos
# -----------------------------

leer_geometria <- function(path_shp){
  if(!file.exists(path_shp)) return(NULL)
  
  geo <- sf::st_read(path_shp, quiet = TRUE)
  
  # Normalizar nombre de columna localidad
  if("LocNombre" %in% names(geo)) geo <- dplyr::rename(geo, localidad = LocNombre)
  if(!("localidad" %in% names(geo))){
    cand <- names(geo)[stringr::str_detect(tolower(names(geo)), "loc")]
    if(length(cand) > 0) geo <- dplyr::rename(geo, localidad = !!cand[1])
  }
  
  geo <- sf::st_transform(geo, 4326)
  geo$localidad <- stringr::str_squish(as.character(geo$localidad))
  geo
}

leer_consumo_localidad <- function(path_consumo){
  if(!file.exists(path_consumo)){
    stop("No existe el archivo: ", path_consumo)
  }
  
  df <- readr::read_csv(path_consumo, show_col_types = FALSE)
  
  req_cols <- c("fecha","localidad","consumo_m3")
  faltan <- setdiff(req_cols, names(df))
  if(length(faltan) > 0){
    stop("Faltan columnas: ", paste(faltan, collapse=", "),
         "\nColumnas encontradas: ", paste(names(df), collapse=", "))
  }
  
  df %>%
    mutate(
      fecha = as.Date(fecha),
      localidad = stringr::str_squish(as.character(localidad)),
      consumo_m3 = as.numeric(consumo_m3),
      anio = lubridate::year(fecha),
      mes_num = lubridate::month(fecha),
      mes = lubridate::month(fecha, label = TRUE, abbr = TRUE)
    ) %>%
    arrange(fecha, localidad)
}

leer_actividades <- function(path_activ){
  if(file.exists(path_activ)){
    readr::read_delim(path_activ, delim = ",", show_col_types = FALSE, trim_ws = TRUE) %>%
      mutate(fecha = as.Date(fecha))
  } else {
    NULL
  }
}

geometria <- leer_geometria(path_shp)
consumo   <- leer_consumo_localidad(path_consumo)
activ     <- leer_actividades(path_activ)
activ <- activ[,-1]


# -----------------------------
# 1) Moran por localidad
# -----------------------------
library(dplyr)

consumo_loc <- consumo %>%
  group_by(localidad) %>%
  summarise(
    consumo_mean = mean(consumo_m3, na.rm = TRUE),
    .groups = "drop"
  )



library(sf)

geo_cons <- geometria %>%
  left_join(consumo_loc, by = "localidad")

geo_cons_urb <- geo_cons %>%
  filter(localidad != "SUMAPAZ")


library(spdep)

# vecinos
nb <- poly2nb(geo_cons_urb, queen = TRUE)

# pesos espaciales
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)


moran.test(
  geo_cons_urb$consumo_mean,
  lw,
  zero.policy = TRUE
)

# 
# Se evaluó la presencia de autocorrelación espacial
# en el consumo promedio de agua por localidad mediante el estadístico de Moran. 
# Los resultados evidencian una autocorrelación espacial positiva y estadísticamente 
# significativa (Moran I = 0.31, p = 0.004), lo que indica que localidades vecinas 
# presentan niveles similares de consumo. Este hallazgo justifica la incorporación 
# de un efecto espacial estructurado en el modelamiento de la demanda hídrica.

# ==========================================================
# ST-CAR mensual (Bogotá) con INLA
# y_it = beta0 + beta' X_t + u_i (CAR) + gamma_t (RW1) + eps_it
# ==========================================================

# ---- 0) Paquetes ----
library(sf)
library(dplyr)
library(tidyr)
library(spdep)

# INLA (recomendado instalar desde el repo oficial si hace falta)
# install.packages("INLA", repos=c(getOption("repos"),
#   INLA="https://inla.r-inla-download.org/R/stable"), dep=TRUE)
library(INLA)

# ---- 1) Inputs esperados ----
# geometria: sf con columna 'localidad' y geometría POLYGON
# consumo: tibble con columnas fecha (Date), localidad (chr), consumo_m3 (num),
#          anio (num), mes_num (num)
# activ: tibble con columnas fecha (Date), actividad (chr), valor (num)

# ---- 2) Quitar Sumapaz y preparar geometría ----
geo_urb <- geometria %>%
  filter(localidad != "SUMAPAZ") %>%
  st_make_valid()

# ---- 3) Panel y covariables temporales (wide) ----
# activ: long -> wide con columnas Lluvia, ConsumoEnergía, Poblacion
activ_wide <- activ %>%
  mutate(actividad = make.names(actividad)) %>%  # por si hay acentos/espacios
  pivot_wider(names_from = actividad, values_from = valor) %>%
  arrange(fecha)

# ---- 4) Consumo (urbano) + join covariables ----
cons_urb <- consumo %>%
  filter(localidad != "SUMAPAZ") %>%
  left_join(activ_wide, by = "fecha")

# Chequeo rápido: si faltan covariables en algunas fechas
# (si hay NA, INLA puede fallar; decide imputar o filtrar)
# sapply(cons_urb[, c("Lluvia","ConsumoEnergía","Poblacion")], function(x) sum(is.na(x)))

# ---- 5) Asegurar panel completo (todas las localidades x todas las fechas) ----
# (esto evita que INLA "vea" un panel irregular)
locs <- sort(unique(geo_urb$localidad))
fechas <- sort(unique(cons_urb$fecha))

panel <- tidyr::expand_grid(localidad = locs, fecha = fechas) %>%
  left_join(cons_urb, by = c("localidad","fecha")) %>%
  mutate(
    anio = ifelse(is.na(anio), as.integer(format(fecha, "%Y")), anio),
    mes_num = ifelse(is.na(mes_num), as.integer(format(fecha, "%m")), mes_num)
  )

# Si hay meses/localidades sin consumo, decide: imputar o filtrar.
# Para modelar "consumo observado", filtramos NA en respuesta:
panel_obs <- panel %>% filter(!is.na(consumo_m3))

# ---- 6) Indexación: localidad y tiempo ----
# id espacial (1..n)
id_map <- tibble(localidad = locs, id_loc = seq_along(locs))
panel_obs <- panel_obs %>%
  left_join(id_map, by = "localidad")

# índice temporal t (1..T) sobre fechas ordenadas
t_map <- tibble(fecha = fechas, t = seq_along(fechas))
panel_obs <- panel_obs %>%
  left_join(t_map, by = "fecha")

# estacionalidad opcional (mes factor)
panel_obs <- panel_obs %>%
  mutate(mes_f = factor(mes_num, levels = 1:12, labels = month.abb))

# ---- 7) Variable respuesta (recomendación: log1p) ----
panel_obs <- panel_obs %>%
  mutate(
    y = log1p(consumo_m3),
    # Escalado recomendado para estabilidad (opcional)
    lluvia_sc = as.numeric(scale(Lluvia)),
    energia_sc = as.numeric(scale(ConsumoEnergía)),
    pobl_sc = as.numeric(scale(log(Poblacion)))  # población anual -> log y escalar
  )

# ---- 8) Grafo CAR (vecindad) desde geometría ----
# Crear nb y guardar graph para INLA
nb <- poly2nb(geo_urb, queen = TRUE)

# Verificar islas (localidades sin vecinos)
# which(card(nb) == 0); geo_urb$localidad[which(card(nb) == 0)]

# Convertir a "graph" INLA (archivo temporal)
graph_file <- tempfile(fileext = ".adj")
nb2INLA(file = graph_file, nb = nb)

# ---- 9) Fórmula INLA ----
# Modelo base:
# y ~ 1 + lluvia + energia + pobl + u_i(CAR) + gamma_t(RW1) + (opcional) mes_f

formula_stcar <- y ~ 1 +
  lluvia_sc + energia_sc + pobl_sc +
  f(id_loc, model = "besag", graph = graph_file, scale.model = TRUE) +
  f(t, model = "rw1", constr = TRUE)

fit_stcar <- inla(
  formula_stcar,
  family = "gaussian",
  data = panel_obs,
  control.predictor = list(compute = TRUE),
  control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
  control.fixed = list(expand.factor.strategy = "inla")
)

# ---- 11) Resultados principales ----
print(fit_stcar$summary.fixed)       # betas
print(fit_stcar$dic$dic)             # DIC
print(fit_stcar$waic$waic)           # WAIC

# Efecto espacial u_i
u_sum <- fit_stcar$summary.random$id_loc %>%
  mutate(id_loc = as.integer(ID)) %>%
  left_join(id_map, by = "id_loc")

# Efecto temporal gamma_t
g_sum <- fit_stcar$summary.random$t %>%
  mutate(t = as.integer(ID)) %>%
  left_join(t_map, by = "t")

# ---- 12) Modelo comparativo SIN CAR (para ver cuánto aporta el espacio) ----
formula_nospace <- y ~ 1 +
  lluvia_sc + energia_sc + pobl_sc +
  f(t, model = "rw1", constr = TRUE) +
  mes_f

fit_nospace <- inla(
  formula_nospace,
  family = "gaussian",
  data = panel_obs,
  control.predictor = list(compute = TRUE),
  control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
  control.fixed = list(expand.factor.strategy = "inla")
)

cat("\n--- Comparación (más bajo es mejor) ---\n")
cat("ST-CAR  WAIC:", fit_stcar$waic$waic, " DIC:", fit_stcar$dic$dic, "\n")
cat("NoSpace WAIC:", fit_nospace$waic$waic, " DIC:", fit_nospace$dic$dic, "\n")

u_raw <- fit_stcar$summary.random$id_loc
head(u_raw)


#Creamos un objeto limpio y lo unimos a la geometría.

library(dplyr)

u_i <- u_raw %>%
  transmute(
    id_loc = as.integer(ID),
    u_mean = mean,
    u_q025 = `0.025quant`,
    u_q975 = `0.975quant`
  )

# unir con el mapa de localidades
geo_u <- geo_urb %>%
  left_join(id_map, by = "localidad") %>%
  left_join(u_i, by = "id_loc")


stopifnot(!any(is.na(geo_u$u_mean)))

## 2️⃣ Mapa del efecto espacial (ggplot)

library(ggplot2)

ggplot(geo_u) +
  geom_sf(aes(fill = u_mean), color = "white", size = 0.2) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = expression(u[i])
  ) +
  labs(
    title = "Efecto espacial persistente del consumo de agua",
    subtitle = "Modelo CAR espacio–tiempo (2019–2024)",
    caption = "Valores positivos indican consumo sistemáticamente mayor al promedio,\nuna vez controlados efectos temporales y covariables."
  ) +
  theme_minimal()


### 🔎 Cómo leer este mapa

# Rojo→ localidades con consumo estructuralmente alto
# Azul → localidades con consumo estructuralmente bajo
# Blanco→ comportamiento promedio
#  Esto NO es consumo observado, es efecto residual estructural.
# ---------------------
## ⃣ Localidades con efecto claramente distinto de cero
  
geo_u <- geo_u %>%
  mutate(
    sig = case_when(
      u_q025 > 0 ~ "Alto persistente",
      u_q975 < 0 ~ "Bajo persistente",
      TRUE       ~ "No significativo"
    )
  )

table(geo_u$sig)


ggplot(geo_u) +
  geom_sf(aes(fill = sig), color = "white", size = 0.2) +
  scale_fill_manual(
    values = c(
      "Alto persistente" = "#B2182B",
      "Bajo persistente" = "#2166AC",
      "No significativo" = "grey80"
    )
  ) +
  labs(
    title = "Clasificación espacial del consumo persistente",
    fill = ""
  ) +
  theme_minimal()

# ==========================================================
# PASO 2) GRAFICAR LA TENDENCIA TEMPORAL gamma_t (RW1) -- INLA
# Objetivo:
#   - Evolución mensual 2019–2024
#   - Banda creíble 95%
#   - (Opcional) marcar eventos estructurales
# Requiere en memoria:
#   - fit_stcar (INLA, con f(t, model="rw1"))
#   - t_map (data.frame/tibble con columnas: fecha, t)
#     * t = 1..T en el mismo orden usado para ajustar el modelo
# ==========================================================

library(dplyr)
library(ggplot2)

# ---- 2.1) Extraer resumen posterior de gamma_t ----
# INLA guarda la tendencia temporal en summary.random$t
g_raw <- fit_stcar$summary.random$t

# Construir tabla limpia con media e intervalos
gamma_t <- g_raw %>%
  transmute(
    t = as.integer(ID),
    g_mean = mean,
    g_q025 = `0.025quant`,
    g_q975 = `0.975quant`
  ) %>%
  # Unir con fechas (clave para eje X)
  left_join(t_map, by = "t") %>%
  arrange(fecha)

# Chequeo rápido
stopifnot(!any(is.na(gamma_t$fecha)))

# ---- 2.2) Gráfica principal: tendencia + banda creíble ----
p_gamma <- ggplot(gamma_t, aes(x = fecha, y = g_mean)) +
  geom_ribbon(aes(ymin = g_q025, ymax = g_q975), alpha = 0.2) +
  geom_line(linewidth = 0.7) +
  labs(
    title = expression(paste("Tendencia temporal ", gamma[t], " (2019–2024)")),
    subtitle = "Media posterior y banda creíble 95% (modelo espacio–tiempo con CAR)",
    x = NULL,
    y = expression(gamma[t])
  ) +
  theme_minimal()

print(p_gamma)

# ---- 2.5) (Opcional) Tabla resumen para reporte ----
# Identificar meses donde la tendencia cambia más (diferencias)
gamma_t <- gamma_t %>%
  mutate(
    delta = c(NA, diff(g_mean)),
    abs_delta = abs(delta)
  )

# Top 10 mayores cambios (por magnitud) en la tendencia
top_cambios <- gamma_t %>%
  filter(!is.na(abs_delta)) %>%
  arrange(desc(abs_delta)) %>%
  select(fecha, g_mean, delta) %>%
  slice(1:10)

print(top_cambios)

# ==========================================================
# PASO 3) MORAN DE RESIDUOS  (¿el CAR "resolvió" la dependencia espacial?)
# y PASO 4) ROBUSTEZ: AR(1) en lugar de RW1
# ----------------------------------------------------------
# Requiere en memoria (del pipeline previo):
#   - fit_stcar     : modelo INLA ST-CAR con RW1 (SIN mes_f)
#   - panel_obs     : data usada en INLA (con columnas: y, id_loc, t, fecha, localidad)
#   - geo_urb       : sf sin SUMAPAZ, en el mismo orden de localidades usado para vecinos
#   - id_map        : (localidad, id_loc)
#   - nb_urb / lw_urb (o recrear nb y lw desde geo_urb)
#   - graph_file    : archivo .adj para INLA (si vas a ajustar AR1 también)
# ==========================================================

library(dplyr)
library(spdep)
library(INLA)

# ----------------------------------------------------------
# PASO 3A) (Recomendado) Moran sobre RESIDUO PROMEDIO por localidad
# Idea: si el CAR está bien, el residuo espacial (promediado en el tiempo)
#       debería tener Moran cercano a 0 y p-value no significativo.
# ----------------------------------------------------------

# 1) Obtener media posterior del predictor lineal (eta) para cada observación
#    Nota: si modelaste y = log1p(consumo_m3), el residuo está en esa escala.
eta_mean <- fit_stcar$summary.linear.predictor$mean

# 2) Residuo en escala del modelo
#    residual = y_observado - E[eta | datos]
panel_res <- panel_obs %>%
  mutate(
    eta_mean = eta_mean,
    resid = y - eta_mean
  )

# 3) Agregar por localidad (promedio temporal del residuo)
res_loc <- panel_res %>%
  group_by(id_loc) %>%
  summarise(resid_mean = mean(resid, na.rm = TRUE), .groups = "drop") %>%
  left_join(id_map, by = "id_loc")

# 4) Asegurar pesos espaciales (si no los tienes, recrearlos desde geo_urb)
#    OJO: esto debe usar el MISMO set de localidades (sin SUMAPAZ).
nb_urb <- poly2nb(geo_urb, queen = TRUE)
lw_urb <- nb2listw(nb_urb, style = "W", zero.policy = TRUE)

# 5) Ordenar res_loc para que coincida con el orden de geo_urb en nb_urb
#    poly2nb usa el orden de filas de geo_urb.
#    Necesitamos resid_mean en el mismo orden.
res_loc_ord <- geo_urb %>%
  left_join(id_map, by = "localidad") %>%
  left_join(res_loc %>% select(id_loc, resid_mean), by = "id_loc")

stopifnot(!any(is.na(res_loc_ord$resid_mean)))

# 6) Moran I de residuos
moran_res <- moran.test(res_loc_ord$resid_mean, lw_urb, zero.policy = TRUE)
print(moran_res) 

# ==========================================================
# PASO 4) ROBUSTEZ: cambiar RW1 -> AR(1) y comparar
# ==========================================================
# ----------------------------------------------------------
# 4.1) Definir fórmula con AR(1) (mismo espacio, mismas covariables)
# ----------------------------------------------------------
# Nota: Reusa graph_file creado con nb2INLA, y los mismos datos panel_obs.

formula_stcar_ar1 <- y ~ 1 +
  lluvia_sc + energia_sc + pobl_sc +
  f(id_loc, model = "besag", graph = graph_file, scale.model = TRUE) +
  f(t, model = "ar1")

# ----------------------------------------------------------
# 4.2) Ajustar modelo AR(1)
# ----------------------------------------------------------
fit_stcar_ar1 <- inla(
  formula_stcar_ar1,
  family = "gaussian",
  data = panel_obs,
  control.predictor = list(compute = TRUE),
  control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE),
  control.fixed = list(expand.factor.strategy = "inla")
)

# ----------------------------------------------------------
# 4.3) Comparar métricas y betas (RW1 vs AR1)
# ----------------------------------------------------------
cat("\n--- Comparación RW1 vs AR1 (más bajo es mejor) ---\n")
cat("RW1  WAIC:", fit_stcar$waic$waic, " DIC:", fit_stcar$dic$dic, "\n")
cat("AR1  WAIC:", fit_stcar_ar1$waic$waic, " DIC:", fit_stcar_ar1$dic$dic, "\n\n")

cat("--- Betas (RW1) ---\n")
print(fit_stcar$summary.fixed[, c("mean","sd","0.025quant","0.975quant")])

cat("\n--- Betas (AR1) ---\n")
print(fit_stcar_ar1$summary.fixed[, c("mean","sd","0.025quant","0.975quant")])

# ----------------------------------------------------------
# 4.4) Extra: parámetro de autocorrelación AR(1)
# ----------------------------------------------------------
# INLA reporta hyperpar: usualmente "Rho for t"
cat("\n--- Hiperparámetros (AR1) ---\n")
print(fit_stcar_ar1$summary.hyperpar)

# ==========================================================
# (Opcional) Repetir Moran de residuos para el AR(1)
# ==========================================================

eta_mean_ar1 <- fit_stcar_ar1$summary.linear.predictor$mean

panel_res_ar1 <- panel_obs %>%
  mutate(
    eta_mean = eta_mean_ar1,
    resid = y - eta_mean
  )

res_loc_ar1 <- panel_res_ar1 %>%
  group_by(id_loc) %>%
  summarise(resid_mean = mean(resid, na.rm = TRUE), .groups = "drop")

res_loc_ord_ar1 <- geo_urb %>%
  left_join(id_map, by = "localidad") %>%
  left_join(res_loc_ar1, by = "id_loc")

stopifnot(!any(is.na(res_loc_ord_ar1$resid_mean)))

moran_res_ar1 <- moran.test(res_loc_ord_ar1$resid_mean, lw_urb, zero.policy = TRUE)
cat("\n--- Moran residuos (AR1) ---\n")
print(moran_res_ar1)

#Se evaluaron dos especificaciones para el efecto temporal común:
#un paseo aleatorio de primer orden (RW1) y un proceso autorregresivo AR(1). 
#La comparación mediante criterios de información bayesianos mostró un ajuste 
#sustancialmente mejor para el modelo con AR(1) (ΔWAIC ≈ 39), 
#lo que indica la presencia de una fuerte persistencia temporal en el consumo mensual de agua. 
#Los coeficientes asociados a las covariables climáticas y socioeconómicas se mantuvieron 
#estables entre ambas especificaciones, lo que sugiere robustez de los resultados
#frente a la elección del modelo temporal
# ==========================================================
# EXPORT FIGURES (ENGLISH) — PLOS Water
# Saves all key figures to outputs/figures_plos/
# ==========================================================
# Fig1 Moran (scatter), Fig2 mapa  u i u  i ​   , Fig3 clasificación  u i u  i ​   , Fig4 tendencia  γ t γ  t ​    RW1, Fig5 tendencia AR1, Fig6 comparación RW1 vs AR1 (WAIC
# ---- 0) Create output folder ----
out_dir <- "outputs/figures_plos"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- 1) A clean journal theme (PLOS-friendly) ----
library(ggplot2)

theme_plos <- theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 11),
    legend.title = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

# Helper to save both PNG + PDF
save_both <- function(plot, filename, width=9, height=5){
  ggsave(file.path(out_dir, paste0(filename, ".png")),
         plot, width = width, height = height, dpi = 600, bg = "white")
  ggsave(file.path(out_dir, paste0(filename, ".pdf")),
         plot, width = width, height = height, device = cairo_pdf)
}

# ==========================================================
# FIG 1) Moran scatterplot (mean consumption by locality)
# Requires: geo_cons_urb, lw (from your Moran section)
# ==========================================================
library(spdep)

# Moran scatter (base plot) -> we reproduce in ggplot style:
w_lag <- lag.listw(lw, geo_cons_urb$consumo_mean, zero.policy = TRUE)

moran_df <- data.frame(
  x = geo_cons_urb$consumo_mean,
  wx = as.numeric(w_lag)
)

p_moran <- ggplot(moran_df, aes(x = x, y = wx)) +
  geom_point(alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    title = "Moran scatterplot of mean water consumption",
    subtitle = "Spatial lag vs. local mean consumption (urban localities; Sumapaz excluded)",
    x = "Mean consumption (m³)",
    y = "Spatial lag of mean consumption"
  ) +
  theme_plos

save_both(p_moran, "Fig1_MoranScatter", width = 8, height = 5)

# ==========================================================
# FIG 2) Map of spatial effect u_i (posterior mean)
# Requires: geo_u with columns u_mean (already in your code)
# ==========================================================

p_u_mean <- ggplot(geo_u) +
  geom_sf(aes(fill = u_mean), color = "white", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    name = expression(u[i])
  ) +
  labs(
    title = "Persistent spatial effect on water consumption",
    subtitle = "Posterior mean of structured spatial effect (CAR)",
    caption = "Positive values indicate systematically higher consumption after controlling for temporal dynamics and covariates."
  ) +
  theme_plos

save_both(p_u_mean, "Fig2_SpatialEffect_u_mean", width = 8.5, height = 5.5)

# ==========================================================
# FIG 3) Map: classification of u_i (credible interval vs 0)
# Requires: geo_u with column sig already created
# ==========================================================

# Convert labels to English
geo_u$sig_en <- dplyr::recode(
  geo_u$sig,
  "Alto persistente" = "Persistently high",
  "Bajo persistente" = "Persistently low",
  "No significativo" = "Not significant"
)

p_u_sig <- ggplot(geo_u) +
  geom_sf(aes(fill = sig_en), color = "white", linewidth = 0.2) +
  scale_fill_manual(values = c(
    "Persistently high" = "#B2182B",
    "Persistently low"  = "#2166AC",
    "Not significant"   = "grey80"
  )) +
  labs(
    title = "Spatial classification of persistent consumption patterns",
    subtitle = "Based on 95% credible intervals of u_i",
    fill = NULL
  ) +
  theme_plos

save_both(p_u_sig, "Fig3_SpatialEffect_u_class", width = 8.5, height = 5.5)

# ==========================================================
# FIG 4) Temporal trend gamma_t for RW1 (mean + 95% band)
# Requires: gamma_t (table produced in your Step 2, RW1)
# ==========================================================

p_gamma_rw1 <- ggplot(gamma_t, aes(x = fecha, y = g_mean)) +
  geom_ribbon(aes(ymin = g_q025, ymax = g_q975), alpha = 0.2) +
  geom_line(linewidth = 0.7) +
  labs(
    title = expression(paste("Common temporal trend ", gamma[t], " (RW1)")),
    subtitle = "Posterior mean and 95% credible band (space–time CAR model)",
    x = NULL,
    y = expression(gamma[t])
  ) +
  theme_plos

save_both(p_gamma_rw1, "Fig4_TemporalTrend_RW1", width = 9, height = 4.8)

# Optional with events (English labels)
if(exists("eventos")){
  eventos_en <- eventos %>%
    dplyr::mutate(evento = dplyr::recode(
      evento,
      "Inicio COVID (aprox.)" = "COVID onset (approx.)",
      "Reapertura (aprox.)"   = "Reopening (approx.)"
    ))
  
  p_gamma_rw1_events <- p_gamma_rw1 +
    geom_vline(data = eventos_en, aes(xintercept = fecha_evento),
               linetype = "dashed", linewidth = 0.5) +
    geom_text(
      data = eventos_en,
      aes(x = fecha_evento, y = max(gamma_t$g_q975, na.rm = TRUE), label = evento),
      angle = 90, vjust = -0.4, hjust = 0, size = 3
    ) +
    coord_cartesian(clip = "off") +
    theme(plot.margin = margin(5.5, 40, 5.5, 5.5))
  
  save_both(p_gamma_rw1_events, "Fig4b_TemporalTrend_RW1_events", width = 9, height = 4.8)
}

# ==========================================================
# FIG 5) Temporal trend gamma_t for AR1 (mean + 95% band)
# Requires: fit_stcar_ar1, t_map
# ==========================================================

g_raw_ar1 <- fit_stcar_ar1$summary.random$t

gamma_t_ar1 <- g_raw_ar1 %>%
  dplyr::transmute(
    t = as.integer(ID),
    g_mean = mean,
    g_q025 = `0.025quant`,
    g_q975 = `0.975quant`
  ) %>%
  dplyr::left_join(t_map, by = "t") %>%
  dplyr::arrange(fecha)

p_gamma_ar1 <- ggplot(gamma_t_ar1, aes(x = fecha, y = g_mean)) +
  geom_ribbon(aes(ymin = g_q025, ymax = g_q975), alpha = 0.2) +
  geom_line(linewidth = 0.7) +
  labs(
    title = expression(paste("Common temporal trend ", gamma[t], " (AR(1))")),
    subtitle = "Posterior mean and 95% credible band (space–time CAR model)",
    x = NULL,
    y = expression(gamma[t])
  ) +
  theme_plos

save_both(p_gamma_ar1, "Fig5_TemporalTrend_AR1", width = 9, height = 4.8)

# ==========================================================
# FIG 6) Model comparison (WAIC/DIC) RW1 vs AR1
# Requires: fit_stcar, fit_stcar_ar1
# ==========================================================

comp <- data.frame(
  Model = c("RW1", "AR(1)"),
  WAIC  = c(fit_stcar$waic$waic, fit_stcar_ar1$waic$waic),
  DIC   = c(fit_stcar$dic$dic,   fit_stcar_ar1$dic$dic)
)

comp_long <- tidyr::pivot_longer(comp, cols = c("WAIC","DIC"),
                                 names_to = "Criterion", values_to = "Value")

p_comp <- ggplot(comp_long, aes(x = Model, y = Value, group = Criterion)) +
  geom_point(size = 2.6) +
  geom_line() +
  facet_wrap(~Criterion, scales = "free_y") +
  labs(
    title = "Model comparison: RW1 vs AR(1)",
    subtitle = "Lower values indicate better fit",
    x = NULL, y = NULL
  ) +
  theme_plos

save_both(p_comp, "Fig6_ModelComparison_WAIC_DIC", width = 7.5, height = 4.5)

# ---- Done ----
message("Saved figures to: ", normalizePath(out_dir))


# ==========================================================
# EXPORT RESULTS (CSV) — PLOS Water
# Saves key outputs so you don't need to re-run INLA
# ==========================================================

out_res <- "outputs/results_plos"
if(!dir.exists(out_res)) dir.create(out_res, recursive = TRUE)

# Helper to write csv safely
wcsv <- function(df, name){
  readr::write_csv(df, file.path(out_res, paste0(name, ".csv")))
}

# ----------------------------------------------------------
# 0) Save fitted models (optional but HIGHLY recommended)
# ----------------------------------------------------------
saveRDS(
  list(
    fit_rw1 = fit_stcar,
    fit_ar1 = fit_stcar_ar1,
    id_map = id_map,
    t_map = t_map
  ),
  file.path(out_res, "inla_models_and_index_maps.rds")
)

# ----------------------------------------------------------
# 1) Model comparison table (WAIC/DIC + deltas)
# ----------------------------------------------------------
model_comp <- dplyr::tibble(
  model = c("RW1", "AR1"),
  waic  = c(fit_stcar$waic$waic, fit_stcar_ar1$waic$waic),
  dic   = c(fit_stcar$dic$dic,   fit_stcar_ar1$dic$dic)
) %>%
  dplyr::mutate(
    delta_waic = waic - min(waic),
    delta_dic  = dic  - min(dic)
  )

wcsv(model_comp, "model_comparison_waic_dic")

# ----------------------------------------------------------
# 2) Fixed effects (betas) — RW1
# ----------------------------------------------------------
betas_rw1 <- as.data.frame(fit_stcar$summary.fixed) %>%
  tibble::rownames_to_column("term") %>%
  dplyr::select(term, mean, sd, `0.025quant`, `0.5quant`, `0.975quant`, mode, kld) %>%
  dplyr::mutate(model = "RW1")

wcsv(betas_rw1, "fixed_effects_RW1")

# ----------------------------------------------------------
# 3) Fixed effects (betas) — AR1
# ----------------------------------------------------------
betas_ar1 <- as.data.frame(fit_stcar_ar1$summary.fixed) %>%
  tibble::rownames_to_column("term") %>%
  dplyr::select(term, mean, sd, `0.025quant`, `0.5quant`, `0.975quant`, mode, kld) %>%
  dplyr::mutate(model = "AR1")

wcsv(betas_ar1, "fixed_effects_AR1")

# Also a combined table (handy)
wcsv(dplyr::bind_rows(betas_rw1, betas_ar1), "fixed_effects_RW1_AR1")

# ----------------------------------------------------------
# 4) Spatial effect u_i — RW1 (posterior mean + CI)
# Requires: geo_u (already created in your script)
# ----------------------------------------------------------
u_export <- geo_u %>%
  sf::st_drop_geometry() %>%
  dplyr::select(localidad, id_loc, u_mean, u_q025, u_q975, sig) %>%
  dplyr::mutate(
    sig_en = dplyr::recode(
      sig,
      "Alto persistente" = "Persistently high",
      "Bajo persistente" = "Persistently low",
      "No significativo" = "Not significant"
    )
  )

wcsv(u_export, "spatial_effect_u_RW1")

# (Optional) Save geometry too as GeoPackage for later mapping without re-running
sf::st_write(geo_u, file.path(out_res, "spatial_effect_u_RW1.gpkg"),
             delete_dsn = TRUE, quiet = TRUE)

# ----------------------------------------------------------
# 5) Temporal trend gamma_t — RW1
# Requires: gamma_t (already created)
# ----------------------------------------------------------
gamma_rw1_export <- gamma_t %>%
  dplyr::transmute(
    date = fecha,
    t,
    gamma_mean = g_mean,
    gamma_q025 = g_q025,
    gamma_q975 = g_q975,
    model = "RW1"
  )

wcsv(gamma_rw1_export, "temporal_trend_gamma_RW1")

# ----------------------------------------------------------
# 6) Temporal trend gamma_t — AR1
# (we rebuild it to be safe)
# ----------------------------------------------------------
g_raw_ar1 <- fit_stcar_ar1$summary.random$t

gamma_ar1 <- g_raw_ar1 %>%
  dplyr::transmute(
    t = as.integer(ID),
    gamma_mean = mean,
    gamma_q025 = `0.025quant`,
    gamma_q975 = `0.975quant`
  ) %>%
  dplyr::left_join(t_map, by = "t") %>%
  dplyr::arrange(fecha) %>%
  dplyr::transmute(
    date = fecha,
    t,
    gamma_mean,
    gamma_q025,
    gamma_q975,
    model = "AR1"
  )

wcsv(gamma_ar1, "temporal_trend_gamma_AR1")
wcsv(dplyr::bind_rows(gamma_rw1_export, gamma_ar1), "temporal_trend_gamma_RW1_AR1")

# ----------------------------------------------------------
# 7) Hyperparameters (useful for Methods/Appendix)
# ----------------------------------------------------------
hyper_rw1 <- as.data.frame(fit_stcar$summary.hyperpar) %>%
  tibble::rownames_to_column("hyperparameter") %>%
  dplyr::mutate(model = "RW1")

hyper_ar1 <- as.data.frame(fit_stcar_ar1$summary.hyperpar) %>%
  tibble::rownames_to_column("hyperparameter") %>%
  dplyr::mutate(model = "AR1")

wcsv(hyper_rw1, "hyperparameters_RW1")
wcsv(hyper_ar1, "hyperparameters_AR1")
wcsv(dplyr::bind_rows(hyper_rw1, hyper_ar1), "hyperparameters_RW1_AR1")

# ----------------------------------------------------------
# 8) Moran results (consumption + residuals)
# Requires that you already ran:
#   - moran.test on mean consumption (you did)
#   - moran_res (RW1 residual Moran) and moran_res_ar1 (AR1 residual Moran)
# If they exist, we export them.
# ----------------------------------------------------------

moran_to_df <- function(mt, label){
  dplyr::tibble(
    test = label,
    moran_I = as.numeric(mt$estimate[["Moran I statistic"]]),
    expectation = as.numeric(mt$estimate[["Expectation"]]),
    variance = as.numeric(mt$estimate[["Variance"]]),
    z = unname(mt$statistic),
    p_value = mt$p.value
  )
}

moran_tbl <- dplyr::bind_rows(
  moran_to_df(moran.test(geo_cons_urb$consumo_mean, lw, zero.policy = TRUE),
              "Moran mean consumption (urban)"),
  if(exists("moran_res")) moran_to_df(moran_res, "Moran residuals (RW1)") else NULL,
  if(exists("moran_res_ar1")) moran_to_df(moran_res_ar1, "Moran residuals (AR1)") else NULL
)

wcsv(moran_tbl, "moran_tests_summary")

message("Saved CSV results to: ", normalizePath(out_res))







