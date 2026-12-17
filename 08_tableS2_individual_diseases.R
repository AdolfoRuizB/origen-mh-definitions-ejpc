############################################################
# SUPPLEMENTARY TABLE S2. Prevalence of individual diseases included in the
# composite outcomes, overall, by BMI category and by sex
#
# Columns: Disease | Overall | Normal weight | Overweight | Obesity | p (BMI) |
#          Male | Female | p (sex)
#
# Poblacion analitica, limpieza y outcomes identicos al script de la Tabla 1
# (01_table1_characteristics.R): IMC >=18.5, sexo valido y
# clasificacion resoluble en ambas definiciones (N = 94,713).
# Porcentajes sobre participantes con dato valido en cada enfermedad.
# P: prueba chi-cuadrada.
# Solo imprime / visualiza; no guarda archivos.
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

    Sexo_male = if_else(Sexo_bin == "Male", 1L, 0L),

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

cat("\nN analitico:", nrow(datos), "\n")

# == Grupos ====================================================================

datos <- datos %>%
  mutate(
    Cat_IMC = case_when(
      Normopeso == 1L ~ "Normal weight",
      Sobrepeso == 1L ~ "Overweight",
      Obesidad  == 1L ~ "Obesity",
      TRUE            ~ NA_character_
    ),
    Cat_IMC = factor(Cat_IMC, levels = c("Normal weight", "Overweight", "Obesity"))
  )

idx_nw <- !is.na(datos$Cat_IMC) & datos$Cat_IMC == "Normal weight"
idx_ow <- !is.na(datos$Cat_IMC) & datos$Cat_IMC == "Overweight"
idx_ob <- !is.na(datos$Cat_IMC) & datos$Cat_IMC == "Obesity"
idx_m  <- datos$Sexo_bin == "Male"
idx_f  <- datos$Sexo_bin == "Female"

# == Funciones de formato ======================================================

fmt_n <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

# n (%) con separador de miles; 1 decimal, o 2 decimales si el % es < 0.1
fmt_n_pct_s1 <- function(x) {
  n   <- sum(x == 1L, na.rm = TRUE)
  tot <- sum(!is.na(x))
  if (tot == 0) return(NA_character_)
  pct <- 100 * n / tot
  dec <- if (pct > 0 & round(pct, 1) < 0.1) 2 else 1
  paste0(fmt_n(n), " (", formatC(pct, format = "f", digits = dec), "%)")
}

p_chi <- function(x, grp) {
  df <- data.frame(x = x, g = grp) %>% filter(!is.na(x), !is.na(g))
  tt <- table(df$x, df$g)
  if (nrow(tt) < 2 || ncol(tt) < 2) return(NA_real_)
  suppressWarnings(tryCatch(chisq.test(tt)$p.value, error = function(e) NA_real_))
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
fmt_p_ast <- fmt_p

# == Especificacion de filas ===================================================

spec_s1 <- tribble(
  ~Seccion,                   ~Etiqueta,                              ~Variable,
  "CARDIOVASCULAR DISEASE",   "Cardiovascular disease (overall)",     "CVD",
  "CARDIOVASCULAR DISEASE",   "Acute myocardial infarction",          "cvd_1",
  "CARDIOVASCULAR DISEASE",   "Cerebral infarction (stroke)",         "cvd_2",
  "CARDIOVASCULAR DISEASE",   "Ischemic coronary artery disease",     "cvd_3",
  "CARDIOVASCULAR DISEASE",   "Peripheral arterial disease",          "cvd_4",
  "CARDIOVASCULAR DISEASE",   "Atherosclerosis",                      "cvd_5",
  "CARDIOVASCULAR DISEASE",   "Heart failure",                        "cvd_6",
  "FATTY LIVER DISEASE",      "Fatty liver disease",                  "higado_bin",
  "CHRONIC KIDNEY DISEASE",   "Chronic kidney disease (overall)",     "ENF_RENAL",
  "CHRONIC KIDNEY DISEASE",   "Chronic kidney disease (diagnosis)",   "renal_1",
  "CHRONIC KIDNEY DISEASE",   "Renal insufficiency",                  "renal_2",
  "CHRONIC KIDNEY DISEASE",   "Dialysis due to renal disease",        "renal_3",
  "CHRONIC KIDNEY DISEASE",   "Hemodialysis",                         "renal_4"
)

resumir_fila <- function(var, etiqueta) {
  x <- datos[[var]]
  tibble(
    Disease  = etiqueta,
    Overall  = fmt_n_pct_s1(x),
    NW       = fmt_n_pct_s1(x[idx_nw]),
    OW       = fmt_n_pct_s1(x[idx_ow]),
    OB       = fmt_n_pct_s1(x[idx_ob]),
    p_bmi    = fmt_p_ast(p_chi(x, datos$Cat_IMC)),
    Male     = fmt_n_pct_s1(x[idx_m]),
    Female   = fmt_n_pct_s1(x[idx_f]),
    p_sex    = fmt_p_ast(p_chi(x, datos$Sexo_bin))
  )
}

fila_seccion <- function(seccion) {
  tibble(Disease = seccion, Overall = "", NW = "", OW = "", OB = "",
         p_bmi = "", Male = "", Female = "", p_sex = "")
}

tabla_s1 <- bind_rows(
  lapply(unique(spec_s1$Seccion), function(sec) {
    sub <- spec_s1 %>% filter(Seccion == sec)
    bind_rows(
      fila_seccion(sec),
      bind_rows(lapply(seq_len(nrow(sub)), function(i) {
        resumir_fila(sub$Variable[i], sub$Etiqueta[i])
      }))
    )
  })
)

names(tabla_s1) <- c(
  "Disease",
  paste0("Overall (N=",       fmt_n(nrow(datos)), ")"),
  paste0("Normal weight (N=", fmt_n(sum(idx_nw)), ")"),
  paste0("Overweight (N=",    fmt_n(sum(idx_ow)), ")"),
  paste0("Obesity (N=",       fmt_n(sum(idx_ob)), ")"),
  "p",
  paste0("Male (N=",          fmt_n(sum(idx_m)),  ")"),
  paste0("Female (N=",        fmt_n(sum(idx_f)),  ")"),
  "p "
)

# Control: denominadores validos por enfermedad (deben ser ~N total)
cat("\nDenominadores validos por enfermedad:\n")
print(sapply(spec_s1$Variable, function(v) sum(!is.na(datos[[v]]))))

# == Salida ====================================================================

print(tabla_s1, n = Inf, width = Inf)
if (interactive()) View(tabla_s1)

pie_tabla_s1 <- paste0(
  "Data are presented as n (%). P values were obtained using the \u03c7\u00b2 test."
)
cat("\n", pie_tabla_s1, "\n")
