############################################################
# FIGURA 3. DOT PLOT AUC: MetS vs Zembic - PIPELINE TABLA 2
# Eje Y: 2 filas (MetS-based, Zembic et al.)
# Eje X: AUC + IC 95% DeLong
# 4 puntos por fila: Overall, Normal weight, Overweight, Obesity
# 3 paneles (facet): CVD | FLD | CKD
#
# CORRECCION:
# Edad homologada con Tabla 2 y Supplementary Table 2:
#   Edad = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
#
# R 4.5.3.
############################################################

library(dplyr)
library(readr)
library(stringr)
library(pROC)
library(ggplot2)

# Ruta al archivo de cuestionario de oriGen (solicitar acceso; ver README).
ruta_base <- "path/to/CUESTIONARIO_oriGen-100k_v1.tsv"
base      <- read_tsv(ruta_base, show_col_types = FALSE)

# Ano de referencia para estimar edad desde ano de nacimiento.
ANIO_REFERENCIA <- 2025L

# -- Funciones auxiliares ------------------------------------------------------

normalizar_texto <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- iconv(x, from = "", to = "UTF-8", sub = "")
  x <- trimws(x)
  x <- str_to_upper(x)
  x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT", sub = "")
  gsub("[[:space:]]+", " ", x)
}

safe_bool <- function(x) {
  y <- normalizar_texto(x)
  case_when(
    y %in% c("TRUE", "VERDADERO", "SI", "1", "YES") ~ 1L,
    y %in% c("FALSE", "FALSO", "NO", "0")                  ~ 0L,
    TRUE                                                    ~ NA_integer_
  )
}

# Limpieza por rango fisiologico: fuera de [lo, hi] -> NA.
clip_rango <- function(x, lo, hi) {
  if_else(!is.na(x) & x >= lo & x <= hi, x, NA_real_)
}

# -- Preparacion de datos ------------------------------------------------------

datos <- base %>%
  transmute(
    # Fuentes de edad, igual que Tabla 2 y Supplementary Table 2
    EDAD_REGISTRO_RAW = suppressWarnings(as.numeric(PARTICIPANTE.EDAD_REGISTRO)),
    ANIO_NACIMIENTO   = suppressWarnings(as.numeric(PARTICIPANTE.YYYY_NACIMIENTO)),
    EDAD_INBODY_RAW   = suppressWarnings(as.numeric(INBODY.Age)),

    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    SEXO = case_when(
      SEXO_RAW %in% c("H", "HOMBRE", "MASCULINO", "MALE", "MAN")        ~ "HOMBRE",
      SEXO_RAW %in% c("M", "MUJER", "F", "FEMENINO", "FEMALE", "WOMAN") ~ "MUJER",
      TRUE ~ NA_character_
    ),

    IMC     = suppressWarnings(as.numeric(ANTROPOMETRIA.IMC)),
    CINTURA = suppressWarnings(as.numeric(ANTROPOMETRIA.CIRCUNFERENCIA_CINTURA)),
    ICC     = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    TG      = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    HDL     = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    TAS     = suppressWarnings(as.numeric(METABOLICOS.SISTOLICA)),
    TAD     = suppressWarnings(as.numeric(METABOLICOS.DIASTOLICA)),

    AYUNO_HORAS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSA_RAW = suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)),

    # Diagnostico y tratamiento glucemico
    diabetes           = safe_bool(HISTORIA_MEDICA.DIABETES),
    diabetes_tipo1     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO1),
    diabetes_tipo2     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO2),
    pastillas_glucosa  = safe_bool(HISTORIA_MEDICA.PASTILL_CONTROL_AZUCAR),
    insulina_glucosa   = safe_bool(HISTORIA_MEDICA.INSULINA_CONTROL_AZUCAR),
    tratamiento_azucar = safe_bool(HISTORIA_MEDICA.TRATAMIENTO_AZUCAR),

    # Tratamientos empleados en MetS y Zembic
    medicamento_presion = safe_bool(HISTORIA_MEDICA.PASTILLAS_PRESION_ALTA),
    med_lipidos_bin     = safe_bool(HISTORIA_MEDICA.TRATA_MEDICAMENTO),

    # Outcomes
    cvd_1 = safe_bool(HISTORIA_MEDICA.INFARTO_AGUDO_MIOCARDIO),
    cvd_2 = safe_bool(HISTORIA_MEDICA.INFARTO_CEREBRAL),
    cvd_3 = safe_bool(HISTORIA_MEDICA.ENF_CORONARIA_ISQ),
    cvd_4 = safe_bool(HISTORIA_MEDICA.ENF_ARTERIAL_PERIF),
    cvd_5 = safe_bool(HISTORIA_MEDICA.ATEROESCLEROSIS),
    cvd_6 = safe_bool(HISTORIA_MEDICA.INSUFICIENCIA_CARDIACA),

    higado_raw = safe_bool(HISTORIA_MEDICA.HIGADO_GRASO),

    renal_1 = safe_bool(HISTORIA_MEDICA.ENFERMEDAD_RENAL_CRONICA),
    renal_2 = safe_bool(HISTORIA_MEDICA.INSUFICIENCIA_RENAL),
    renal_3 = safe_bool(HISTORIA_MEDICA.DIALISIS_POR_RENAL),
    renal_4 = safe_bool(HISTORIA_MEDICA.HEMODIALISIS)
  ) %>%
  mutate(
    # Edad desde ano de nacimiento
    EDAD_NACIMIENTO = if_else(
      !is.na(ANIO_NACIMIENTO) &
        ANIO_NACIMIENTO >= 1900 &
        ANIO_NACIMIENTO <= ANIO_REFERENCIA,
      as.numeric(ANIO_REFERENCIA - ANIO_NACIMIENTO),
      NA_real_
    ),

    # Limpieza individual de cada fuente de edad
    EDAD_REGISTRO = clip_rango(EDAD_REGISTRO_RAW, 18, 110),
    EDAD_NACIMIENTO = clip_rango(EDAD_NACIMIENTO, 18, 110),
    EDAD_INBODY = clip_rango(EDAD_INBODY_RAW, 18, 110),

    # Edad final homologada
    EDAD = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
  ) %>%
  mutate(
    # Limpieza fisiologica
    IMC         = clip_rango(IMC,         12,   70),
    CINTURA     = clip_rango(CINTURA,     50,  200),
    ICC         = clip_rango(ICC,        0.6,  1.5),
    GLUCOSA_RAW = clip_rango(GLUCOSA_RAW, 40,  600),
    TG          = clip_rango(TG,          20, 2000),
    HDL         = clip_rango(HDL,         10,  150),
    TAS         = clip_rango(TAS,         70,  260),
    TAD         = clip_rango(TAD,         40,  160)
  ) %>%
  mutate(
    # Glucosa cuantitativa valida solo con ayuno >=8 h
    GLUCOSA = if_else(
      !is.na(AYUNO_HORAS) & AYUNO_HORAS >= 8,
      GLUCOSA_RAW,
      NA_real_
    ),

    # Outcomes compuestos
    CVD = case_when(
      cvd_1 == 1L | cvd_2 == 1L | cvd_3 == 1L |
        cvd_4 == 1L | cvd_5 == 1L | cvd_6 == 1L ~ 1L,
      !is.na(cvd_1) | !is.na(cvd_2) | !is.na(cvd_3) |
        !is.na(cvd_4) | !is.na(cvd_5) | !is.na(cvd_6) ~ 0L,
      TRUE ~ NA_integer_
    ),

    HIGADO_GRASO = case_when(
      higado_raw == 1L ~ 1L,
      higado_raw == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),

    ENF_RENAL = case_when(
      renal_1 == 1L | renal_2 == 1L | renal_3 == 1L | renal_4 == 1L ~ 1L,
      !is.na(renal_1) | !is.na(renal_2) |
        !is.na(renal_3) | !is.na(renal_4) ~ 0L,
      TRUE ~ NA_integer_
    ),

    ESTADO_PESO = case_when(
      IMC >= 18.5 & IMC < 25 ~ "Normal weight",
      IMC >= 25   & IMC < 30 ~ "Overweight",
      IMC >= 30              ~ "Obesity",
      TRUE                   ~ NA_character_
    ),

    # -------------------------------------------------------------------------
    # DEFINICIONES DE SALUD METABOLICA
    # -------------------------------------------------------------------------

    tratamiento_glucosa = case_when(
      pastillas_glucosa == 1L |
        insulina_glucosa == 1L |
        tratamiento_azucar == 1L ~ 1L,
      !is.na(pastillas_glucosa) |
        !is.na(insulina_glucosa) |
        !is.na(tratamiento_azucar) ~ 0L,
      TRUE ~ NA_integer_
    ),

    # ========================= ZEMBIC ET AL. =========================

    zembic_diabetes = case_when(
      diabetes == 1L ~ 1L,
      diabetes == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),

    zembic_presion = case_when(
      (!is.na(TAS) & TAS >= 130) |
        medicamento_presion == 1L ~ 1L,
      !is.na(TAS) |
        !is.na(medicamento_presion) ~ 0L,
      TRUE ~ NA_integer_
    ),

    zembic_icc = case_when(
      SEXO == "MUJER"  & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      SEXO == "MUJER"  & !is.na(ICC) & ICC < 0.95  ~ 0L,
      SEXO == "HOMBRE" & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      SEXO == "HOMBRE" & !is.na(ICC) & ICC < 1.03  ~ 0L,
      TRUE ~ NA_integer_
    ),

    zembic_componentes_validos = rowSums(!is.na(cbind(
      zembic_diabetes,
      zembic_presion,
      zembic_icc
    ))),

    zembic_n = if_else(
      zembic_componentes_validos == 3L,
      zembic_diabetes + zembic_presion + zembic_icc,
      NA_integer_
    ),

    Zembic_bin = case_when(
      !is.na(zembic_n) & zembic_n == 0L ~ 0L,
      !is.na(zembic_n) & zembic_n >= 1L ~ 1L,
      TRUE ~ NA_integer_
    ),

    # ======================= METS ARMONIZADO ========================

    mets_cintura = case_when(
      SEXO == "HOMBRE" & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      SEXO == "HOMBRE" & !is.na(CINTURA) & CINTURA < 90  ~ 0L,
      SEXO == "MUJER"  & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      SEXO == "MUJER"  & !is.na(CINTURA) & CINTURA < 80  ~ 0L,
      TRUE ~ NA_integer_
    ),

    mets_tg = case_when(
      (!is.na(TG) & TG >= 150) |
        med_lipidos_bin == 1L ~ 1L,
      !is.na(TG) |
        !is.na(med_lipidos_bin) ~ 0L,
      TRUE ~ NA_integer_
    ),

    mets_hdl = case_when(
      (SEXO == "HOMBRE" & !is.na(HDL) & HDL < 40) |
        (SEXO == "MUJER" & !is.na(HDL) & HDL < 50) |
        med_lipidos_bin == 1L ~ 1L,
      !is.na(HDL) |
        !is.na(med_lipidos_bin) ~ 0L,
      TRUE ~ NA_integer_
    ),

    mets_presion = case_when(
      (!is.na(TAS) & TAS >= 130) |
        (!is.na(TAD) & TAD >= 85) |
        medicamento_presion == 1L ~ 1L,
      !is.na(TAS) |
        !is.na(TAD) |
        !is.na(medicamento_presion) ~ 0L,
      TRUE ~ NA_integer_
    ),

    mets_glucosa = case_when(
      (!is.na(GLUCOSA) & GLUCOSA >= 100) |
        diabetes == 1L |
        diabetes_tipo1 == 1L |
        diabetes_tipo2 == 1L |
        pastillas_glucosa == 1L |
        insulina_glucosa == 1L |
        tratamiento_azucar == 1L ~ 1L,
      !is.na(GLUCOSA) |
        !is.na(diabetes) |
        !is.na(diabetes_tipo1) |
        !is.na(diabetes_tipo2) |
        !is.na(pastillas_glucosa) |
        !is.na(insulina_glucosa) |
        !is.na(tratamiento_azucar) ~ 0L,
      TRUE ~ NA_integer_
    ),

    mets_componentes_validos = rowSums(!is.na(cbind(
      mets_cintura,
      mets_tg,
      mets_hdl,
      mets_presion,
      mets_glucosa
    ))),

    mets_n = if_else(
      mets_componentes_validos == 5L,
      mets_cintura + mets_tg + mets_hdl + mets_presion + mets_glucosa,
      NA_integer_
    ),

    MetS_bin = case_when(
      !is.na(mets_n) & mets_n <= 1L ~ 0L,
      !is.na(mets_n) & mets_n >= 2L ~ 1L,
      TRUE ~ NA_integer_
    ),

    SEXO_F = factor(SEXO, levels = c("MUJER", "HOMBRE"))
  ) %>%
  filter(
    !is.na(ESTADO_PESO),
    !is.na(SEXO),
    !is.na(MetS_bin),
    !is.na(Zembic_bin)
  )

# -- Funcion: AUC + IC 95% DeLong ----------------------------------------------

calc_auc_ic <- function(df, outcome_var, def_var, def_label, outcome_label, estrato_label) {

  d <- df %>%
    filter(
      !is.na(.data[[outcome_var]]),
      !is.na(.data[[def_var]])
    ) %>%
    mutate(
      Y = as.integer(.data[[outcome_var]]),
      X = as.integer(.data[[def_var]])
    )

  if (n_distinct(d$Y) < 2 | n_distinct(d$X) < 2 | nrow(d) < 20) return(NULL)

  roc_obj <- tryCatch(
    roc(d$Y, d$X, quiet = TRUE, ci = TRUE),
    error = function(e) NULL
  )

  if (is.null(roc_obj)) return(NULL)

  ci_vals <- tryCatch(
    ci.auc(roc_obj, method = "delong"),
    error = function(e) NULL
  )

  if (is.null(ci_vals)) return(NULL)

  tibble(
    Stratum    = estrato_label,
    Outcome    = outcome_label,
    Definition = def_label,
    AUC        = round(as.numeric(auc(roc_obj)), 3),
    CI_low     = round(ci_vals[1], 3),
    CI_high    = round(ci_vals[3], 3)
  )
}

# -- Construir tabla de AUCs ---------------------------------------------------

outcomes_list <- list(
  list(var = "CVD",          label = "CVD"),
  list(var = "HIGADO_GRASO", label = "FLD"),
  list(var = "ENF_RENAL",    label = "CKD")
)

definiciones_list <- list(
  list(var = "MetS_bin",   label = "A"),
  list(var = "Zembic_bin", label = "B")
)

estratos_list <- list(
  list(label = "Total",       df = datos),
  list(label = "Normal weight", df = datos %>% filter(ESTADO_PESO == "Normal weight")),
  list(label = "Overweight",    df = datos %>% filter(ESTADO_PESO == "Overweight")),
  list(label = "Obesity",       df = datos %>% filter(ESTADO_PESO == "Obesity"))
)

tabla_aucs <- bind_rows(lapply(estratos_list, function(est) {
  bind_rows(lapply(outcomes_list, function(out) {
    bind_rows(lapply(definiciones_list, function(def) {
      calc_auc_ic(est$df, out$var, def$var, def$label, out$label, est$label)
    }))
  }))
})) %>%
  mutate(
    Stratum    = factor(Stratum, levels = c("Total", "Normal weight", "Overweight", "Obesity")),
    Outcome    = factor(Outcome, levels = sapply(outcomes_list, `[[`, "label")),
    Definition = factor(Definition, levels = c("A", "B"))
  )

# -- Comparacion DeLong pareada: MetS vs Zembic --------------------------------

# Valores P en formato EJPC: cero inicial; <0.001; >0.99; 3 decimales si
# P redondea por debajo de 0.01 o si redondear a 2 decimales daria 0.05;
# 2 decimales en otro caso.
fmt_p <- function(p) {
  vapply(p, function(v) {
    if (is.na(v))  return(NA_character_)
    if (v < 0.001) return("<0.001")
    if (v > 0.99)  return(">0.99")
    if (v >= 0.0495 && v < 0.05) return(formatC(v, format = "f", digits = 4))
    if (v < 0.0095 || (v >= 0.045 && v < 0.0495)) return(formatC(v, format = "f", digits = 3))
    formatC(v, format = "f", digits = 2)
  }, character(1))
}

comparar_auc <- function(df, outcome_var, outcome_label, estrato_label) {

  d <- df %>%
    filter(
      !is.na(.data[[outcome_var]]),
      !is.na(MetS_bin),
      !is.na(Zembic_bin)
    ) %>%
    mutate(Y = as.integer(.data[[outcome_var]]))

  if (n_distinct(d$Y) < 2 || nrow(d) < 20) return(NULL)

  roc_m <- tryCatch(
    roc(d$Y, as.numeric(d$MetS_bin), quiet = TRUE, ci = TRUE),
    error = function(e) NULL
  )

  roc_z <- tryCatch(
    roc(d$Y, as.numeric(d$Zembic_bin), quiet = TRUE, ci = TRUE),
    error = function(e) NULL
  )

  if (is.null(roc_m) || is.null(roc_z)) return(NULL)

  ci_m <- as.numeric(ci.auc(roc_m, method = "delong"))
  ci_z <- as.numeric(ci.auc(roc_z, method = "delong"))

  auc_m <- as.numeric(auc(roc_m))
  auc_z <- as.numeric(auc(roc_z))

  prueba <- tryCatch(
    roc.test(roc_m, roc_z, method = "delong", paired = TRUE),
    error = function(e) NULL
  )

  tibble(
    Stratum    = estrato_label,
    Outcome    = outcome_label,
    N          = nrow(d),
    Events     = sum(d$Y == 1L),
    AUC_MetS   = sprintf("%.3f (%.3f-%.3f)", auc_m, ci_m[1], ci_m[3]),
    AUC_Zembic = sprintf("%.3f (%.3f-%.3f)", auc_z, ci_z[1], ci_z[3]),
    Diff_Zembic_minus_MetS = round(auc_z - auc_m, 3),
    p_DeLong   = if (is.null(prueba)) NA_character_ else fmt_p(prueba$p.value),
    p_exact    = if (is.null(prueba)) NA_real_ else signif(prueba$p.value, 3)
  )
}

tabla_comparacion <- bind_rows(lapply(estratos_list, function(est) {
  bind_rows(lapply(outcomes_list, function(out) {
    comparar_auc(est$df, out$var, out$label, est$label)
  }))
}))

cat("\n=== AUC por definicion + comparacion DeLong pareada (MetS vs Zembic) ===\n")
cat("Diff = AUC(Zembic) - AUC(MetS); Diff > 0 y p < 0.05 => Zembic discrimina mejor\n\n")
print(as.data.frame(tabla_comparacion), row.names = FALSE)

# -- Posiciones Y --------------------------------------------------------------

str_offset <- c(
  "Total"       =  0.30,
  "Normal weight" =  0.10,
  "Overweight"    = -0.10,
  "Obesity"       = -0.30
)

df_plot <- tabla_aucs %>%
  mutate(
    y_base = if_else(Definition == "A", 2, 1),
    y_pos  = y_base + str_offset[as.character(Stratum)]
  )

y_def_labels <- df_plot %>%
  group_by(Definition) %>%
  summarise(y_mid = mean(y_pos), .groups = "drop")

# -- Colores y formas por estrato ----------------------------------------------

colores_str <- c(
  "Total"       = "black",
  "Normal weight" = "#2171B5",
  "Overweight"    = "#238B45",
  "Obesity"       = "#CB181D"
)

formas_str <- c(
  "Total"       = 18,
  "Normal weight" = 16,
  "Overweight"    = 17,
  "Obesity"       = 15
)

# -- Grafica ------------------------------------------------------------------

p <- ggplot(
  df_plot,
  aes(
    x = AUC,
    y = y_pos,
    color = Stratum,
    shape = Stratum
  )
) +
  geom_vline(
    xintercept = 0.5,
    linetype = "dashed",
    color = "gray60",
    linewidth = 0.64
  ) +
  geom_hline(
    yintercept = 1.5,
    color = "gray80",
    linewidth = 0.64,
    inherit.aes = FALSE
  ) +
  geom_errorbar(orientation = "y",
    aes(xmin = CI_low, xmax = CI_high),
    width = 0.10,
    linewidth = 0.96
  ) +
  geom_point(aes(size = Stratum)) +
  facet_wrap(~ Outcome, nrow = 1, scales = "free_x") +
  scale_color_manual(values = colores_str, name = "BMI category") +
  scale_shape_manual(values = formas_str, name = "BMI category") +
  scale_size_manual(
    values = c(
      "Total" = 5.6,
      "Normal weight" = 4.0,
      "Overweight" = 4.0,
      "Obesity" = 4.0
    ),
    guide = "none"
  ) +
  guides(
    color = guide_legend(override.aes = list(size = 7, linewidth = 1.4)),
    shape = guide_legend(override.aes = list(size = 7, linewidth = 1.4))
  ) +
  scale_x_continuous(
    breaks = seq(0.45, 0.80, by = 0.05),
    labels = function(x) sprintf("%.2f", x)
  ) +
  scale_y_continuous(
    breaks = y_def_labels$y_mid,
    labels = paste("Definition", y_def_labels$Definition),
    limits = c(0.5, 2.7)
  ) +
  labs(
    title = NULL,
    x     = "AUC (95% CI)",
    y     = NULL
  ) +
  theme_minimal(base_size = 18) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 19,
      hjust = 0.5,
      margin = margin(b = 12)
    ),
    strip.text = element_text(
      face = "bold",
      size = 13,
      color = "gray20"
    ),
    strip.background = element_rect(
      fill = "gray95",
      color = NA
    ),
    axis.text.x = element_text(
      size = 13,
      color = "gray20",
      angle = 30,
      hjust = 1
    ),
    axis.text.y = element_text(
      size = 13,
      color = "gray20",
      face = "bold"
    ),
    axis.title.x = element_text(
      size = 14,
      margin = margin(t = 6)
    ),
    legend.title = element_text(
      face = "bold",
      size = 13
    ),
    legend.text = element_text(size = 12),
    legend.position = "bottom",
    legend.key.size = grid::unit(1.1, "cm"),
    panel.grid.major.x = element_line(
      color = "gray92",
      linewidth = 0.3
    ),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    panel.background = element_rect(
      fill = "white",
      color = NA
    ),
    plot.margin = margin(24, 32, 24, 32)
  )

print(p)

print(p)

# == EXPORTACION (formato EJPC) ================================================
# PDF vectorial (cairo_pdf) y TIFF a 300 dpi con compresion LZW; fuente
# sans-serif por defecto de ggplot2. La figura se guarda automaticamente en
# dir_salida (la carpeta se crea si no existe); cambiala aqui si lo prefieres.
dir_salida <- "figures"  # output folder, relative to the working directory
guardar_figura <- function(plot, nombre, ancho, alto, dpi = 300) {
  dir.create(dir_salida, showWarnings = FALSE, recursive = TRUE)
  archivos <- file.path(normalizePath(dir_salida, mustWork = FALSE),
                        paste0(nombre, c(".pdf", ".tiff")))
  ok_pdf <- tryCatch({
    suppressWarnings(ggsave(archivos[1], plot, width = ancho, height = alto,
                            units = "in", device = cairo_pdf, bg = "white"))
    TRUE
  }, error = function(err) {
    message("  cairo_pdf no disponible (", conditionMessage(err), "); se usa pdf()")
    suppressWarnings(ggsave(archivos[1], plot, width = ancho, height = alto,
                            units = "in", device = "pdf", bg = "white"))
    TRUE
  })
  suppressWarnings(ggsave(archivos[2], plot, width = ancho, height = alto,
                          units = "in", dpi = dpi, device = "tiff",
                          compression = "lzw", bg = "white"))
  for (f in archivos) {
    cat(if (file.exists(f)) "\nFigura guardada: " else "\nNO se pudo guardar: ", f, "\n", sep = "")
  }
  invisible(archivos)
}

guardar_figura(p, "Figure_3", ancho = 10, alto = 6)
