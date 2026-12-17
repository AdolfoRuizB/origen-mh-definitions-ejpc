############################################################
# TABLE 1. Baseline characteristics of the population, overall and by
# metabolic-health status under the conventional (MetS-based) and the
# empirically derived (Zembic et al.) definitions
#
# Columns: Variable | Overall | MH Conv | MUH Conv | p* |
#          MH Emp | MUH Emp | p** | p*** | p****
#
# p*    : MH vs MUH within the conventional definition
# p**   : MH vs MUH within the empirically derived definition
# p***  : MH conventional vs MH empirically derived (overlapping groups)
# p**** : MUH conventional vs MUH empirically derived (overlapping groups)
#
# Poblacion analitica, limpieza, fenotipos y outcomes identicos al
# pipeline homologado (Script_Supple_Table_1). Solo imprime / visualiza.
#
# R 4.5.3.
############################################################

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(tibble)

# Ruta al archivo de cuestionario de oriGen (solicitar acceso; ver README).
ruta_base <- "path/to/CUESTIONARIO_oriGen-100k_v1.tsv"
base      <- read_tsv(ruta_base, show_col_types = FALSE)

# Anio de referencia para estimar la edad desde el anio de nacimiento.
ANIO_REFERENCIA <- 2025L

# == Funciones auxiliares ======================================================

normalizar_texto <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- iconv(x, from = "", to = "UTF-8", sub = "")
  x <- trimws(x)
  x <- str_to_upper(x)
  x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT", sub = "")
  gsub("[[:space:]]+", " ", x)
}

# normalizar_texto() ya translitera acentos, por lo que "SI" cubre tambien la
# variante acentuada.
safe_bool <- function(x) {
  y <- normalizar_texto(x)
  case_when(
    y %in% c("TRUE", "VERDADERO", "SI", "1", "YES") ~ 1L,
    y %in% c("FALSE", "FALSO", "NO", "0")           ~ 0L,
    TRUE                                            ~ NA_integer_
  )
}

# Limpieza por rango fisiologico: cualquier valor fuera de [lo, hi] se vuelve NA.
clip_rango <- function(x, lo, hi) if_else(!is.na(x) & x >= lo & x <= hi, x, NA_real_)

# Media (DE) con separador de miles; 1 decimal (2 para variables en mmol/L).
fmt_mean_sd <- function(x, digits = 1) {
  x <- x[!is.na(x) & is.finite(x)]
  if (length(x) == 0) return(NA_character_)
  f <- function(v) formatC(v, format = "f", digits = digits, big.mark = ",")
  paste0(f(mean(x)), " (", f(sd(x)), ")")
}

fmt_n_pct <- function(x) {
  n   <- sum(x == 1L, na.rm = TRUE)
  tot <- sum(!is.na(x))
  if (tot == 0) return(NA_character_)
  paste0(formatC(n, format = "d", big.mark = ","), " (",
         formatC(100 * n / tot, format = "f", digits = 1), "", ")")
}

p_continuous <- function(x, grp) {
  df <- data.frame(x = x, g = grp) %>% filter(!is.na(x), is.finite(x), !is.na(g))
  if (nrow(df) < 5 || n_distinct(df$g) < 2) return(NA_real_)
  tryCatch(kruskal.test(x ~ g, data = df)$p.value, error = function(e) NA_real_)
}

p_categorical <- function(x, grp) {
  df <- data.frame(x = x, g = grp) %>% filter(!is.na(x), !is.na(g))
  if (nrow(df) < 5) return(NA_real_)
  tt <- table(df$x, df$g)
  if (nrow(tt) < 2 || ncol(tt) < 2) return(NA_real_)
  tryCatch(chisq.test(tt)$p.value, error = function(e) NA_real_)
}

# Comparacion entre dos subgrupos (p.ej. MetS-MH vs Zembic-MH).
# NOTA: los subgrupos se traslapan (mismas personas, dos definiciones); es una
# comparacion descriptiva de grupos tratados como independientes, no pareada.
p_continuous_groups <- function(x_a, x_b) {
  df <- data.frame(
    x = c(x_a, x_b),
    g = c(rep("A", length(x_a)), rep("B", length(x_b)))
  ) %>% filter(!is.na(x), is.finite(x))
  if (nrow(df) < 5 || n_distinct(df$g) < 2) return(NA_real_)
  tryCatch(kruskal.test(x ~ g, data = df)$p.value, error = function(e) NA_real_)
}

p_categorical_groups <- function(x_a, x_b) {
  df <- data.frame(
    x = c(x_a, x_b),
    g = c(rep("A", length(x_a)), rep("B", length(x_b)))
  ) %>% filter(!is.na(x))
  if (nrow(df) < 5 || n_distinct(df$g) < 2) return(NA_real_)
  tt <- table(df$x, df$g)
  if (nrow(tt) < 2) return(NA_real_)
  tryCatch(chisq.test(tt)$p.value, error = function(e) NA_real_)
}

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

# == Preparacion de variables (identica al pipeline homologado) ================

datos_sin_filtro <- base %>%
  transmute(

    EDAD_REGISTRO_RAW = suppressWarnings(as.numeric(PARTICIPANTE.EDAD_REGISTRO)),
    ANIO_NACIMIENTO   = suppressWarnings(as.numeric(PARTICIPANTE.YYYY_NACIMIENTO)),
    EDAD_INBODY_RAW   = suppressWarnings(as.numeric(INBODY.Age)),

    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    Sexo_bin = case_when(
      SEXO_RAW %in% c("H", "HOMBRE", "MASCULINO", "MALE", "MAN")        ~ "Male",
      SEXO_RAW %in% c("M", "MUJER", "F", "FEMENINO", "FEMALE", "WOMAN") ~ "Female",
      TRUE ~ NA_character_
    ),

    IMC     = suppressWarnings(as.numeric(ANTROPOMETRIA.IMC)),
    PESO    = suppressWarnings(as.numeric(INBODY.Weight)),
    CINTURA = suppressWarnings(as.numeric(ANTROPOMETRIA.CIRCUNFERENCIA_CINTURA)),
    ICC     = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    SMM     = suppressWarnings(as.numeric(INBODY.SMM_Skeletal_Muscle_Mass)),
    BFM     = suppressWarnings(as.numeric(INBODY.BFM_Body_Fat_Mass)),
    PBF     = suppressWarnings(as.numeric(INBODY.PBF_Percent_Body_Fat)),
    FC      = suppressWarnings(as.numeric(METABOLICOS.LATIDOS_POR_MIN)),

    talla_raw = suppressWarnings(as.numeric(ANTROPOMETRIA.ESTATURA)),
    talla_cm  = if_else(talla_raw > 3, talla_raw, talla_raw * 100),
    talla_m   = if_else(talla_raw > 3, talla_raw / 100, talla_raw),

    AYUNO_HORAS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSA_RAW = suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)),
    TG          = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    COL_TOTAL   = suppressWarnings(as.numeric(METABOLICOS.COLESTEROL)),
    HDL         = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    LDL         = suppressWarnings(as.numeric(METABOLICOS.LDL)),
    TAS         = suppressWarnings(as.numeric(METABOLICOS.SISTOLICA)),
    TAD         = suppressWarnings(as.numeric(METABOLICOS.DIASTOLICA)),

    # Diagnostico y tratamiento glucemico
    diabetes           = safe_bool(HISTORIA_MEDICA.DIABETES),
    diabetes_tipo1     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO1),
    diabetes_tipo2     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO2),
    pastillas_glucosa  = safe_bool(HISTORIA_MEDICA.PASTILL_CONTROL_AZUCAR),
    insulina_glucosa   = safe_bool(HISTORIA_MEDICA.INSULINA_CONTROL_AZUCAR),
    tratamiento_azucar = safe_bool(HISTORIA_MEDICA.TRATAMIENTO_AZUCAR),

    # Tratamiento y diagnostico cardiovascular/metabolico
    medicamento_presion = safe_bool(HISTORIA_MEDICA.PASTILLAS_PRESION_ALTA),
    med_lipidos_bin     = safe_bool(HISTORIA_MEDICA.TRATA_MEDICAMENTO),

    cvd_1 = safe_bool(HISTORIA_MEDICA.INFARTO_AGUDO_MIOCARDIO),
    cvd_2 = safe_bool(HISTORIA_MEDICA.INFARTO_CEREBRAL),
    cvd_3 = safe_bool(HISTORIA_MEDICA.ENF_CORONARIA_ISQ),
    cvd_4 = safe_bool(HISTORIA_MEDICA.ENF_ARTERIAL_PERIF),
    cvd_5 = safe_bool(HISTORIA_MEDICA.ATEROESCLEROSIS),
    cvd_6 = safe_bool(HISTORIA_MEDICA.INSUFICIENCIA_CARDIACA),
    higado_bin = safe_bool(HISTORIA_MEDICA.HIGADO_GRASO),
    renal_1    = safe_bool(HISTORIA_MEDICA.ENFERMEDAD_RENAL_CRONICA),
    renal_2    = safe_bool(HISTORIA_MEDICA.INSUFICIENCIA_RENAL),
    renal_3    = safe_bool(HISTORIA_MEDICA.DIALISIS_POR_RENAL),
    renal_4    = safe_bool(HISTORIA_MEDICA.HEMODIALISIS)

  ) %>%
  # == LIMPIEZA: valores fuera de rango fisiologico -> NA =======================
  mutate(
    PESO        = clip_rango(PESO,        30,  300),
    talla_cm    = clip_rango(talla_cm,   130,  220),
    talla_m     = clip_rango(talla_m,    1.30, 2.20),
    IMC         = clip_rango(IMC,         12,   70),
    CINTURA     = clip_rango(CINTURA,     50,  200),
    ICC         = clip_rango(ICC,        0.6,  1.5),
    GLUCOSA_RAW = clip_rango(GLUCOSA_RAW, 40,  600),
    TG          = clip_rango(TG,          20, 2000),
    COL_TOTAL   = clip_rango(COL_TOTAL,   50,  500),
    HDL         = clip_rango(HDL,         10,  150),
    LDL         = clip_rango(LDL,         10,  400),
    TAS         = clip_rango(TAS,         70,  260),
    TAD         = clip_rango(TAD,         40,  160),
    PBF         = clip_rango(PBF,          3,   70),
    EDAD_REGISTRO   = clip_rango(EDAD_REGISTRO_RAW, 18, 110),
    ANIO_NACIMIENTO = clip_rango(ANIO_NACIMIENTO, 1900, ANIO_REFERENCIA),
    EDAD_NACIMIENTO = clip_rango(ANIO_REFERENCIA - ANIO_NACIMIENTO, 18, 110),
    EDAD_INBODY     = clip_rango(EDAD_INBODY_RAW, 18, 110),
    Edad = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY),
    SMM  = clip_rango(SMM, 5,  70),
    BFM  = clip_rango(BFM, 2, 120)
  ) %>%
  mutate(

    GLUCOSA = if_else(AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),
    ICE     = if_else(!is.na(CINTURA) & !is.na(talla_cm) & talla_cm >= 130 & talla_cm <= 220,
                      CINTURA / talla_cm, NA_real_),
    SMI     = if_else(!is.na(SMM) & !is.na(talla_m) & talla_m >= 1.30 & talla_m <= 2.20,
                      SMM / talla_m^2, NA_real_),
    FMI     = if_else(!is.na(BFM) & !is.na(talla_m) & talla_m >= 1.30 & talla_m <= 2.20,
                      BFM / talla_m^2, NA_real_),

    TyG = if_else(
      !is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0,
      log((TG * GLUCOSA) / 2), NA_real_
    ),
    VAI = case_when(
      Sexo_bin == "Male" & !is.na(HDL) & HDL > 0 &
        !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (39.68 + 1.88 * IMC)) * (TG / 1.03) * (1.31 / HDL),
      Sexo_bin == "Female" & !is.na(HDL) & HDL > 0 &
        !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (36.58 + 1.89 * IMC)) * (TG / 0.81) * (1.52 / HDL),
      TRUE ~ NA_real_
    ),
    TyG_CINTURA = if_else(!is.na(TyG) & !is.na(CINTURA), TyG * CINTURA, NA_real_),
    TyG_ICE     = if_else(!is.na(TyG) & !is.na(ICE),     TyG * ICE,     NA_real_),
    MCMI        = if_else(
      !is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 &
        !is.na(HDL) & HDL > 0 & !is.na(ICE),
      log((TG * GLUCOSA) / HDL) * ICE, NA_real_
    ),
    GRASA_MUSCULO = if_else(!is.na(BFM) & !is.na(SMM) & SMM > 0, BFM / SMM, NA_real_),
    WWI           = if_else(!is.na(CINTURA) & !is.na(PESO) & PESO > 0,
                            CINTURA / sqrt(PESO), NA_real_),
    BRI           = if_else(!is.na(CINTURA) & !is.na(talla_cm) & talla_cm > 0,
                            364.2 - 365.5 * sqrt(pmax(0,
                              1 - ((CINTURA / (2 * pi))^2 / ((talla_cm / 2)^2)))),
                            NA_real_),
    ABSI          = if_else(!is.na(IMC) & IMC > 0 & !is.na(talla_m) & talla_m > 0 & !is.na(CINTURA),
                            CINTURA / (IMC^(2/3) * talla_m^(1/2)), NA_real_),

    # Outcomes compuestos: 1 si cualquiera es positiva; 0 si ninguna es positiva
    # y al menos una fuente es evaluable; NA solo si todas estan ausentes.
    CVD = case_when(
      cvd_1 == 1L | cvd_2 == 1L | cvd_3 == 1L |
        cvd_4 == 1L | cvd_5 == 1L | cvd_6 == 1L ~ 1L,
      !is.na(cvd_1) | !is.na(cvd_2) | !is.na(cvd_3) |
        !is.na(cvd_4) | !is.na(cvd_5) | !is.na(cvd_6) ~ 0L,
      TRUE ~ NA_integer_
    ),
    ENF_RENAL = case_when(
      renal_1 == 1L | renal_2 == 1L | renal_3 == 1L | renal_4 == 1L ~ 1L,
      !is.na(renal_1) | !is.na(renal_2) |
        !is.na(renal_3) | !is.na(renal_4) ~ 0L,
      TRUE ~ NA_integer_
    ),

    Sexo_male   = if_else(Sexo_bin == "Male",   1L, 0L),
    Sexo_female = if_else(Sexo_bin == "Female", 1L, 0L),

    Normopeso = if_else(!is.na(IMC) & IMC < 25,             1L, 0L),
    Sobrepeso = if_else(!is.na(IMC) & IMC >= 25 & IMC < 30, 1L, 0L),
    Obesidad  = if_else(!is.na(IMC) & IMC >= 30,            1L, 0L),

    Edad_lt40  = if_else(!is.na(Edad) & Edad < 40,              1L, 0L),
    Edad_40_59 = if_else(!is.na(Edad) & Edad >= 40 & Edad < 60, 1L, 0L),
    Edad_ge60  = if_else(!is.na(Edad) & Edad >= 60,             1L, 0L),

    # ========================= ZEMBIC ET AL. =========================
    zembic_diabetes = case_when(
      diabetes == 1L ~ 1L,
      diabetes == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),
    zembic_presion = case_when(
      (!is.na(TAS) & TAS >= 130) | medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(medicamento_presion)              ~ 0L,
      TRUE ~ NA_integer_
    ),
    zembic_icc = case_when(
      Sexo_bin == "Female" & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      Sexo_bin == "Female" & !is.na(ICC) & ICC < 0.95  ~ 0L,
      Sexo_bin == "Male"   & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      Sexo_bin == "Male"   & !is.na(ICC) & ICC < 1.03  ~ 0L,
      TRUE ~ NA_integer_
    ),
    zembic_componentes_validos = rowSums(!is.na(cbind(
      zembic_diabetes, zembic_presion, zembic_icc
    ))),
    zembic_n = if_else(
      zembic_componentes_validos == 3L,
      zembic_diabetes + zembic_presion + zembic_icc,
      NA_integer_
    ),
    Zembic_label = case_when(
      !is.na(zembic_n) & zembic_n == 0L ~ "MH",
      !is.na(zembic_n) & zembic_n >= 1L ~ "MUH",
      TRUE ~ NA_character_
    ),

    # ======================= METS ARMONIZADO ========================
    mets_cintura = case_when(
      Sexo_bin == "Male"   & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      Sexo_bin == "Male"   & !is.na(CINTURA) & CINTURA < 90  ~ 0L,
      Sexo_bin == "Female" & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      Sexo_bin == "Female" & !is.na(CINTURA) & CINTURA < 80  ~ 0L,
      TRUE ~ NA_integer_
    ),
    mets_tg = case_when(
      (!is.na(TG) & TG >= 150) | med_lipidos_bin == 1L ~ 1L,
      !is.na(TG) | !is.na(med_lipidos_bin)             ~ 0L,
      TRUE ~ NA_integer_
    ),
    mets_hdl = case_when(
      (Sexo_bin == "Male"   & !is.na(HDL) & HDL < 40) |
        (Sexo_bin == "Female" & !is.na(HDL) & HDL < 50) |
        med_lipidos_bin == 1L ~ 1L,
      !is.na(HDL) | !is.na(med_lipidos_bin) ~ 0L,
      TRUE ~ NA_integer_
    ),
    mets_presion = case_when(
      (!is.na(TAS) & TAS >= 130) | (!is.na(TAD) & TAD >= 85) |
        medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(TAD) | !is.na(medicamento_presion) ~ 0L,
      TRUE ~ NA_integer_
    ),
    mets_glucosa = case_when(
      (!is.na(GLUCOSA) & GLUCOSA >= 100) |
        diabetes == 1L | diabetes_tipo1 == 1L | diabetes_tipo2 == 1L |
        pastillas_glucosa == 1L | insulina_glucosa == 1L |
        tratamiento_azucar == 1L ~ 1L,
      !is.na(GLUCOSA) | !is.na(diabetes) | !is.na(diabetes_tipo1) |
        !is.na(diabetes_tipo2) | !is.na(pastillas_glucosa) |
        !is.na(insulina_glucosa) | !is.na(tratamiento_azucar) ~ 0L,
      TRUE ~ NA_integer_
    ),
    mets_componentes_validos = rowSums(!is.na(cbind(
      mets_cintura, mets_tg, mets_hdl, mets_presion, mets_glucosa
    ))),
    mets_n = if_else(
      mets_componentes_validos == 5L,
      mets_cintura + mets_tg + mets_hdl + mets_presion + mets_glucosa,
      NA_integer_
    ),
    MetS_label = case_when(
      !is.na(mets_n) & mets_n <= 1L ~ "MH",
      !is.na(mets_n) & mets_n >= 2L ~ "MUH",
      TRUE ~ NA_character_
    )
  )

# == POBLACION ANALITICA COMPARATIVA ===========================================
# IMC valido >=18.5 kg/m2, sexo valido y clasificacion resoluble en ambas
# definiciones.

datos <- datos_sin_filtro %>%
  filter(
    !is.na(IMC),
    IMC >= 18.5,
    !is.na(Sexo_bin),
    !is.na(MetS_label),
    !is.na(Zembic_label)
  )

# == Indices adicionales requeridos por la Tabla 1 =============================
# Lipidos en mg/dL, cintura y talla en cm (misma convencion que VAI, TyG y
# MCMI del pipeline homologado).

datos <- datos %>%
  mutate(
    # Bioquimicos
    TG_HDL  = if_else(!is.na(TG) & !is.na(HDL) & HDL > 0, TG / HDL, NA_real_),
    TC_HDL  = if_else(!is.na(COL_TOTAL) & !is.na(HDL) & HDL > 0, COL_TOTAL / HDL, NA_real_),
    LDL_HDL = if_else(!is.na(LDL) & !is.na(HDL) & HDL > 0, LDL / HDL, NA_real_),
    HDL_LDL = if_else(!is.na(HDL) & !is.na(LDL) & LDL > 0, HDL / LDL, NA_real_),
    NO_HDL  = if_else(!is.na(COL_TOTAL) & !is.na(HDL), COL_TOTAL - HDL, NA_real_),
    AIP     = if_else(!is.na(TG_HDL) & TG_HDL > 0, log10(TG_HDL), NA_real_),
    LCI     = if_else(!is.na(COL_TOTAL) & !is.na(TG) & !is.na(LDL) &
                        !is.na(HDL) & HDL > 0,
                      COL_TOTAL * TG * LDL / HDL, NA_real_),

    # Antropometricos / composicion corporal
    RFM = case_when(
      Sexo_bin == "Male"   & !is.na(talla_cm) & !is.na(CINTURA) & CINTURA > 0 ~
        64 - 20 * (talla_cm / CINTURA),
      Sexo_bin == "Female" & !is.na(talla_cm) & !is.na(CINTURA) & CINTURA > 0 ~
        76 - 20 * (talla_cm / CINTURA),
      TRUE ~ NA_real_
    ),
    FFMI      = if_else(!is.na(PESO) & !is.na(BFM) & !is.na(talla_m) & PESO > BFM,
                        (PESO - BFM) / talla_m^2, NA_real_),
    CONICIDAD = if_else(!is.na(CINTURA) & !is.na(PESO) & PESO > 0 &
                          !is.na(talla_m) & talla_m > 0,
                        (CINTURA / 100) / (0.109 * sqrt(PESO / talla_m)), NA_real_),

    # Compuestos
    TyG_IMC = if_else(!is.na(TyG) & !is.na(IMC), TyG * IMC, NA_real_),
    CMI     = if_else(!is.na(TG_HDL) & !is.na(ICE), TG_HDL * ICE, NA_real_),
    LAP     = case_when(
      Sexo_bin == "Male"   & !is.na(CINTURA) & !is.na(TG) ~ (CINTURA - 65) * TG,
      Sexo_bin == "Female" & !is.na(CINTURA) & !is.na(TG) ~ (CINTURA - 58) * TG,
      TRUE ~ NA_real_
    ),
    METS_IR = if_else(!is.na(GLUCOSA) & !is.na(TG) & !is.na(HDL) & HDL > 1 &
                        !is.na(IMC),
                      log(2 * GLUCOSA + TG) * IMC / log(HDL), NA_real_)
  )

# == Unidades SI (EJPC) =========================================================
# Los criterios de clasificacion y los indices se calculan en mg/dL, como en sus
# formulas originales; solo se convierten a mmol/L las variables que se muestran:
# glucosa / 18.016; trigliceridos / 88.57; colesterol total, HDL, LDL y no-HDL / 38.67.
datos <- datos %>%
  mutate(
    GLUCOSA_SI   = GLUCOSA   / 18.016,
    TG_SI        = TG        / 88.57,
    COL_TOTAL_SI = COL_TOTAL / 38.67,
    HDL_SI       = HDL       / 38.67,
    LDL_SI       = LDL       / 38.67,
    NO_HDL_SI    = NO_HDL    / 38.67
  )

# == Especificacion de filas ===================================================
# Unicode por escape (\uXXXX) para mantener el script en ASCII puro.

spec_tabla <- tribble(
  ~Seccion, ~Etiqueta, ~Variable, ~Tipo,
  "SOCIODEMOGRAPHIC", "Age, years",                    "Edad",       "cont",
  "SOCIODEMOGRAPHIC", "Age <40 years",                 "Edad_lt40",  "cat",
  "SOCIODEMOGRAPHIC", "Age 40\u201359 years",          "Edad_40_59", "cat",
  "SOCIODEMOGRAPHIC", "Age \u226560 years",            "Edad_ge60",  "cat",
  "SOCIODEMOGRAPHIC", "Female sex",                    "Sexo_female", "cat",
  "SOCIODEMOGRAPHIC", "Male sex",                      "Sexo_male",  "cat",

  "ANTHROPOMETRIC MEASURES", "Height, cm",               "talla_cm", "cont",
  "ANTHROPOMETRIC MEASURES", "Weight, kg",               "PESO",     "cont",
  "ANTHROPOMETRIC MEASURES", "Waist circumference, cm",  "CINTURA",  "cont",
  "ANTHROPOMETRIC MEASURES", "Skeletal muscle mass, kg", "SMM",      "cont",
  "ANTHROPOMETRIC MEASURES", "Body fat mass, kg",        "BFM",      "cont",
  "ANTHROPOMETRIC MEASURES", "Body fat percentage, %",   "PBF",      "cont",

  "BIOCHEMICAL / CLINICAL PARAMETERS", "Fasting glucose, mmol/L",        "GLUCOSA_SI",   "cont2",
  "BIOCHEMICAL / CLINICAL PARAMETERS", "Triglycerides, mmol/L",          "TG_SI",        "cont2",
  "BIOCHEMICAL / CLINICAL PARAMETERS", "Total cholesterol, mmol/L",      "COL_TOTAL_SI", "cont2",
  "BIOCHEMICAL / CLINICAL PARAMETERS", "HDL cholesterol, mmol/L",        "HDL_SI",       "cont2",
  "BIOCHEMICAL / CLINICAL PARAMETERS", "LDL cholesterol, mmol/L",        "LDL_SI",       "cont2",
  "BIOCHEMICAL / CLINICAL PARAMETERS", "Systolic blood pressure, mmHg",  "TAS",       "cont",
  "BIOCHEMICAL / CLINICAL PARAMETERS", "Diastolic blood pressure, mmHg", "TAD",       "cont",
  "BIOCHEMICAL / CLINICAL PARAMETERS", "Heart rate, beats/min",          "FC",           "cont",

  "BIOCHEMICAL INDICES", "TG/HDL ratio",                      "TG_HDL",  "cont",
  "BIOCHEMICAL INDICES", "TC/HDL ratio",                      "TC_HDL",  "cont",
  "BIOCHEMICAL INDICES", "LDL/HDL ratio",                     "LDL_HDL", "cont",
  "BIOCHEMICAL INDICES", "HDL/LDL ratio",                     "HDL_LDL", "cont",
  "BIOCHEMICAL INDICES", "Non-HDL cholesterol, mmol/L",       "NO_HDL_SI", "cont2",
  "BIOCHEMICAL INDICES", "Atherogenic index of plasma (AIP)", "AIP",     "cont",
  "BIOCHEMICAL INDICES", "Triglyceride-glucose index (TyG)",  "TyG",     "cont",
  "BIOCHEMICAL INDICES", "Lipid comprehensive index (LCI)",   "LCI",     "cont",

  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "BMI, kg/m\u00b2",                     "IMC",           "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Normal weight",                       "Normopeso",     "cat",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Overweight",                          "Sobrepeso",     "cat",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Obesity",                             "Obesidad",      "cat",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Waist-to-height ratio (WHtR)",        "ICE",           "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Body roundness index (BRI)",          "BRI",           "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Relative fat mass (RFM)",             "RFM",           "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Fat mass index (FMI), kg/m\u00b2",    "FMI",           "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Skeletal muscle index (SMI), kg/m\u00b2", "SMI",       "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Fat-to-muscle ratio",                 "GRASA_MUSCULO", "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Weight-adjusted waist index (WWI)",   "WWI",           "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "A body shape index (ABSI)",           "ABSI",          "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Conicity index",                      "CONICIDAD",     "cont",
  "ANTHROPOMETRIC / BODY COMPOSITION INDICES", "Fat-free mass index (FFMI), kg/m\u00b2", "FFMI",       "cont",

  "COMPOSITE INDICES", "TyG \u00d7 BMI",                 "TyG_IMC",     "cont",
  "COMPOSITE INDICES", "TyG \u00d7 waist circumference", "TyG_CINTURA", "cont",
  "COMPOSITE INDICES", "TyG \u00d7 WHtR",                "TyG_ICE",     "cont",
  "COMPOSITE INDICES", "CMI index",                      "CMI",         "cont",
  "COMPOSITE INDICES", "LAP index",                      "LAP",         "cont",
  "COMPOSITE INDICES", "VAI index",                      "VAI",         "cont",
  "COMPOSITE INDICES", "MCMI index",                     "MCMI",        "cont",
  "COMPOSITE INDICES", "METS-IR index",                  "METS_IR",     "cont",

  "OUTCOMES", "Cardiovascular disease", "CVD",        "cat",
  "OUTCOMES", "Fatty liver disease",    "higado_bin", "cat",
  "OUTCOMES", "Chronic kidney disease", "ENF_RENAL",  "cat"
)

# == Grupos ====================================================================

idx_mh_c  <- datos$MetS_label   == "MH"
idx_muh_c <- datos$MetS_label   == "MUH"
idx_mh_z  <- datos$Zembic_label == "MH"
idx_muh_z <- datos$Zembic_label == "MUH"

resumir_fila <- function(var, etiqueta, tipo) {
  x <- datos[[var]]

  if (tipo %in% c("cont", "cont2")) {
    dig <- if (tipo == "cont2") 2 else 1
    fmt <- function(v) fmt_mean_sd(v, digits = dig)
    p1  <- p_continuous(x, datos$MetS_label)
    p2  <- p_continuous(x, datos$Zembic_label)
    p3  <- p_continuous_groups(x[idx_mh_c],  x[idx_mh_z])
    p4  <- p_continuous_groups(x[idx_muh_c], x[idx_muh_z])
  } else {
    fmt <- fmt_n_pct
    p1  <- p_categorical(x, datos$MetS_label)
    p2  <- p_categorical(x, datos$Zembic_label)
    p3  <- p_categorical_groups(x[idx_mh_c],  x[idx_mh_z])
    p4  <- p_categorical_groups(x[idx_muh_c], x[idx_muh_z])
  }

  tibble(
    Variable = etiqueta,
    Overall  = fmt(x),
    MH_C     = fmt(x[idx_mh_c]),
    MUH_C    = fmt(x[idx_muh_c]),
    p1       = fmt_p(p1),
    MH_Z     = fmt(x[idx_mh_z]),
    MUH_Z    = fmt(x[idx_muh_z]),
    p2       = fmt_p(p2),
    p3       = fmt_p(p3),
    p4       = fmt_p(p4)
  )
}

fila_seccion <- function(seccion) {
  tibble(
    Variable = seccion, Overall = "", MH_C = "", MUH_C = "", p1 = "",
    MH_Z = "", MUH_Z = "", p2 = "", p3 = "", p4 = ""
  )
}

tabla_1 <- bind_rows(
  lapply(unique(spec_tabla$Seccion), function(sec) {
    sub <- spec_tabla %>% filter(Seccion == sec)
    bind_rows(
      fila_seccion(sec),
      bind_rows(lapply(seq_len(nrow(sub)), function(i) {
        resumir_fila(sub$Variable[i], sub$Etiqueta[i], sub$Tipo[i])
      }))
    )
  })
)

# == Encabezados con tamanos muestrales ========================================

fmt_n <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

names(tabla_1) <- c(
  "Variable",
  paste0("Overall\n(N=", fmt_n(nrow(datos)), ")"),
  paste0("MH Definition A\n(n=", fmt_n(sum(idx_mh_c)), ")"),
  paste0("MUH Definition A\n(n=", fmt_n(sum(idx_muh_c)), ")"),
  "p*",
  paste0("MH Definition B\n(n=", fmt_n(sum(idx_mh_z)), ")"),
  paste0("MUH Definition B\n(n=", fmt_n(sum(idx_muh_z)), ")"),
  "p**",
  "p***",
  "p****"
)

# == Salida ====================================================================

print(tabla_1, n = Inf, width = Inf)
if (interactive()) View(tabla_1)

pie_tabla_1 <- paste0(
  "Data are presented as mean (SD) for continuous variables and n (%) for ",
  "categorical variables. Metabolic phenotypes were defined as metabolically ",
  "healthy (MH) or metabolically unhealthy (MUH) under two operational ",
  "definitions: a conventional harmonized metabolic syndrome (MetS)-based ",
  "definition (MUH: \u22652 of 5 components) and the empirically derived Zembic ",
  "et al. definition (MUH: \u22651 of 3 components). p* compares MH versus MUH ",
  "participants within the conventional MetS-based definition. p** compares MH ",
  "versus MUH participants within the empirically derived Zembic et al. ",
  "definition. p*** compares participants classified as MH by the conventional ",
  "MetS-based definition versus those classified as MH by the empirically ",
  "derived Zembic et al. definition. p**** compares participants classified as ",
  "MUH by the conventional MetS-based definition versus those classified as MUH ",
  "by the empirically derived Zembic et al. definition. Because both definitions ",
  "were applied to the same participants, cross-definition comparisons involve ",
  "overlapping groups and are descriptive rather than paired. P values were ",
  "obtained from the Kruskal\u2013Wallis test for continuous variables and the ",
  "\u03c7\u00b2 test for categorical variables. Cardiometabolic indices are grouped as ",
  "biochemical, anthropometric/body-composition and composite indices (formulas ",
  "in Supplementary Table S1). Fasting glucose was evaluated only in participants ",
  "reporting \u22658 h of fasting. Glucose and lipids are shown in mmol/L. AIP, atherogenic index of plasma; TyG, ",
  "triglyceride\u2013glucose index; LCI, lipid comprehensive index; BMI, body mass ",
  "index; WHtR, waist-to-height ratio; BRI, body roundness index; RFM, relative ",
  "fat mass; FMI, fat mass index; SMI, skeletal muscle index; WWI, ",
  "weight-adjusted waist index; ABSI, A Body Shape Index; FFMI, fat-free mass ",
  "index; CMI, cardiometabolic index; LAP, lipid accumulation product; VAI, ",
  "visceral adiposity index; MCMI, modified cardiometabolic index; METS-IR, ",
  "metabolic score for insulin resistance; CVD, cardiovascular disease; FLD, ",
  "fatty liver disease; CKD, chronic kidney disease."
)

cat("\n", pie_tabla_1, "\n")
