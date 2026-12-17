############################################################
# FIGURA 4. DOT PLOT AUC - INDICES CARDIOMETABOLICOS
# 3 graficas: una por outcome (CVD, FLD, CKD)
# Eje Y: indices ordenados de mayor a menor AUC (Overall)
# 4 puntos por indice: Overall, Normal weight, Overweight, Obesity
# IC 95% DeLong
#
# CORRECCION:
# Edad homologada con Tabla 2 y Supplementary Table 2:
#   EDAD = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
#
# CORRECCION 22/09/2026:
# FFMI calculado como (peso - BFM) / talla^2, igual que la Tabla 1 y la
# Supplementary Table 2 (antes: suma de masa libre de grasa segmentaria).
#
# R 4.5.3.
############################################################

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(pROC)
library(ggplot2)

# Ruta al archivo de cuestionario de oriGen (solicitar acceso; ver README).
ruta_base <- "path/to/CUESTIONARIO_oriGen-100k_v1.tsv"
base      <- read_tsv(ruta_base, show_col_types = FALSE)

# Ano de referencia para estimar edad desde ano de nacimiento.
ANIO_REFERENCIA <- 2025L

# -- Funciones auxiliares --------------------------------------------------------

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
    y %in% c("TRUE","VERDADERO","SI","1","YES") ~ 1L,
    y %in% c("FALSE","FALSO","NO","0")               ~ 0L,
    TRUE                                             ~ NA_integer_
  )
}

# Limpieza por rango fisiologico: cualquier valor fuera de [lo, hi] se vuelve NA.
# Se aplica a las variables CRUDAS antes de calcular indices y AUC.
clip_rango <- function(x, lo, hi) if_else(!is.na(x) & x >= lo & x <= hi, x, NA_real_)

# -- Preparacion de datos --------------------------------------------------------

datos <- base %>%
  transmute(
    # Fuentes de edad, igual que Tabla 2 y Supplementary Table 2
    EDAD_REGISTRO_RAW = suppressWarnings(as.numeric(PARTICIPANTE.EDAD_REGISTRO)),
    ANIO_NACIMIENTO   = suppressWarnings(as.numeric(PARTICIPANTE.YYYY_NACIMIENTO)),
    EDAD_INBODY_RAW   = suppressWarnings(as.numeric(INBODY.Age)),
    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    SEXO = case_when(
      SEXO_RAW %in% c("H","HOMBRE","MASCULINO","MALE","MAN")       ~ "Male",
      SEXO_RAW %in% c("M","MUJER","F","FEMENINO","FEMALE","WOMAN") ~ "Female",
      TRUE ~ NA_character_
    ),
    IMC       = suppressWarnings(as.numeric(ANTROPOMETRIA.IMC)),
    PESO      = suppressWarnings(as.numeric(INBODY.Weight)),
    CINTURA   = suppressWarnings(as.numeric(ANTROPOMETRIA.CIRCUNFERENCIA_CINTURA)),
    TALLA_RAW = suppressWarnings(as.numeric(ANTROPOMETRIA.ESTATURA)),
    TALLA_M   = if_else(TALLA_RAW > 3, TALLA_RAW / 100, TALLA_RAW),
    TALLA_CM  = if_else(TALLA_RAW > 3, TALLA_RAW, TALLA_RAW * 100),
    TG        = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    HDL       = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    LDL       = suppressWarnings(as.numeric(METABOLICOS.LDL)),
    CT        = suppressWarnings(as.numeric(METABOLICOS.COLESTEROL)),
    TAS       = suppressWarnings(as.numeric(METABOLICOS.SISTOLICA)),
    TAD       = suppressWarnings(as.numeric(METABOLICOS.DIASTOLICA)),
    ICC       = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    FC        = suppressWarnings(as.numeric(METABOLICOS.LATIDOS_POR_MIN)),
    AYUNO_HORAS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSA   = if_else(
      AYUNO_HORAS >= 8,
      suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)),
      NA_real_
    ),
    BFM    = suppressWarnings(as.numeric(INBODY.BFM_Body_Fat_Mass)),
    SMM    = suppressWarnings(as.numeric(INBODY.SMM_Skeletal_Muscle_Mass)),
    # Diagnostico y tratamiento glucemico
    diabetes           = safe_bool(HISTORIA_MEDICA.DIABETES),
    diabetes_tipo1     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO1),
    diabetes_tipo2     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO2),
    pastillas_glucosa  = safe_bool(HISTORIA_MEDICA.PASTILL_CONTROL_AZUCAR),
    insulina_glucosa   = safe_bool(HISTORIA_MEDICA.INSULINA_CONTROL_AZUCAR),
    tratamiento_azucar = safe_bool(HISTORIA_MEDICA.TRATAMIENTO_AZUCAR),

    # Tratamientos empleados en MetS y Zembic
    medicamento_presion = safe_bool(HISTORIA_MEDICA.PASTILLAS_PRESION_ALTA),
    med_lipidos_bin      = safe_bool(HISTORIA_MEDICA.TRATA_MEDICAMENTO),
    cvd_1  = safe_bool(HISTORIA_MEDICA.INFARTO_AGUDO_MIOCARDIO),
    cvd_2  = safe_bool(HISTORIA_MEDICA.INFARTO_CEREBRAL),
    cvd_3  = safe_bool(HISTORIA_MEDICA.ENF_CORONARIA_ISQ),
    cvd_4  = safe_bool(HISTORIA_MEDICA.ENF_ARTERIAL_PERIF),
    cvd_5  = safe_bool(HISTORIA_MEDICA.ATEROESCLEROSIS),
    cvd_6  = safe_bool(HISTORIA_MEDICA.INSUFICIENCIA_CARDIACA),
    higado_raw = safe_bool(HISTORIA_MEDICA.HIGADO_GRASO),
    renal_1    = safe_bool(HISTORIA_MEDICA.ENFERMEDAD_RENAL_CRONICA),
    renal_2    = safe_bool(HISTORIA_MEDICA.INSUFICIENCIA_RENAL),
    renal_3    = safe_bool(HISTORIA_MEDICA.DIALISIS_POR_RENAL),
    renal_4    = safe_bool(HISTORIA_MEDICA.HEMODIALISIS)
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
    EDAD_REGISTRO   = clip_rango(EDAD_REGISTRO_RAW, 18, 110),
    EDAD_NACIMIENTO = clip_rango(EDAD_NACIMIENTO,   18, 110),
    EDAD_INBODY     = clip_rango(EDAD_INBODY_RAW,   18, 110),

    # Edad final homologada
    EDAD = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
  ) %>%
  # -- LIMPIEZA: valores fuera de rango fisiologico -> NA --------------------------
  # Sobre las variables crudas, ANTES de calcular indices, para que ningun valor
  # imposible contamine los AUC. Mismo criterio que la Tabla 1.
  mutate(
    PESO     = clip_rango(PESO,     30,  300),
    TALLA_CM = clip_rango(TALLA_CM, 130,  220),
    TALLA_M  = clip_rango(TALLA_M,  1.30, 2.20),
    IMC      = clip_rango(IMC,      12,   70),
    CINTURA  = clip_rango(CINTURA,  50,  200),
    GLUCOSA  = clip_rango(GLUCOSA,  40,  600),
    TG       = clip_rango(TG,       20, 2000),
    CT       = clip_rango(CT,       50,  500),
    HDL      = clip_rango(HDL,      10,  150),
    LDL      = clip_rango(LDL,      10,  400),
    TAS      = clip_rango(TAS,      70,  260),
    TAD      = clip_rango(TAD,      40,  160),
    ICC      = clip_rango(ICC,     0.6,  1.5),
    SMM      = clip_rango(SMM,       5,   70),
    BFM      = clip_rango(BFM,       2,  120)
  ) %>%
  mutate(
    # Outcomes compuestos:
    # 1 si cualquiera es positiva; 0 si ninguna es positiva y al menos una
    # fuente es evaluable; NA solo si todas las fuentes estan ausentes.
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
      IMC >= 30               ~ "Obesity",
      TRUE                    ~ NA_character_
    ),

    # -------------------------------------------------------------------------
    # DEFINICIONES DE SALUD METABOLICA
    # Pipeline final de la Tabla 2.
    # Estas variables se construyen para utilizar exactamente la misma
    # poblacion analitica que en las Figuras 1-3 y la Tabla 2.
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

    # Zembic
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
      SEXO == "Female" & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      SEXO == "Female" & !is.na(ICC) & ICC < 0.95  ~ 0L,
      SEXO == "Male"   & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      SEXO == "Male"   & !is.na(ICC) & ICC < 1.03  ~ 0L,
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

    Zembic_bin = case_when(
      !is.na(zembic_n) & zembic_n == 0L ~ 0L,
      !is.na(zembic_n) & zembic_n >= 1L ~ 1L,
      TRUE ~ NA_integer_
    ),

    # MetS armonizado
    mets_cintura = case_when(
      SEXO == "Male"   & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      SEXO == "Male"   & !is.na(CINTURA) & CINTURA < 90  ~ 0L,
      SEXO == "Female" & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      SEXO == "Female" & !is.na(CINTURA) & CINTURA < 80  ~ 0L,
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
      (SEXO == "Male"   & !is.na(HDL) & HDL < 40) |
        (SEXO == "Female" & !is.na(HDL) & HDL < 50) |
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
      mets_cintura, mets_tg, mets_hdl, mets_presion, mets_glucosa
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

    TG_HDL        = TG / HDL,
    CT_HDL        = CT / HDL,
    LDL_HDL       = LDL / HDL,
    HDL_LDL       = HDL / LDL,
    NO_HDL        = CT - HDL,
    AIP           = log10(TG / HDL),
    TyG           = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0,
                            log((TG * GLUCOSA) / 2), NA_real_),
    LCI           = if_else(!is.na(HDL) & HDL > 0 & !is.na(CT) & !is.na(TG) & !is.na(LDL),
                            (CT * TG * LDL) / HDL, NA_real_),
    ICE           = if_else(!is.na(CINTURA) & !is.na(TALLA_CM) & TALLA_CM > 0,
                            CINTURA / TALLA_CM, NA_real_),
    BRI           = if_else(!is.na(CINTURA) & !is.na(TALLA_CM) & TALLA_CM > 0,
                            364.2 - 365.5 * sqrt(pmax(0,
                                                      1 - ((CINTURA/(2*pi))^2 / ((TALLA_CM/2)^2)))),
                            NA_real_),
    RFM           = case_when(
      SEXO == "Male"   & !is.na(TALLA_M) & !is.na(CINTURA) & CINTURA > 0 ~
        64 - 20 * (TALLA_M / (CINTURA / 100)),
      SEXO == "Female" & !is.na(TALLA_M) & !is.na(CINTURA) & CINTURA > 0 ~
        76 - 20 * (TALLA_M / (CINTURA / 100)),
      TRUE ~ NA_real_
    ),
    FMI           = if_else(!is.na(BFM) & !is.na(TALLA_M) & TALLA_M > 0,
                            BFM / TALLA_M^2, NA_real_),
    SMI           = if_else(!is.na(SMM) & !is.na(TALLA_M) & TALLA_M > 0,
                            SMM / TALLA_M^2, NA_real_),
    GRASA_MUSCULO = if_else(!is.na(BFM) & !is.na(SMM) & SMM > 0,
                            BFM / SMM, NA_real_),
    WWI           = if_else(!is.na(CINTURA) & !is.na(PESO) & PESO > 0,
                            CINTURA / sqrt(PESO), NA_real_),
    ABSI          = if_else(!is.na(IMC) & IMC > 0 & !is.na(TALLA_M) & TALLA_M > 0 & !is.na(CINTURA),
                            CINTURA / (IMC^(2/3) * TALLA_M^(1/2)), NA_real_),
    C_INDEX       = if_else(!is.na(PESO) & PESO > 0 & !is.na(TALLA_M) & TALLA_M > 0 & !is.na(CINTURA),
                            (CINTURA / 100) / (0.109 * sqrt(PESO / TALLA_M)), NA_real_),
    METS_VF       = if_else(
      !is.na(TyG) & !is.na(ICE) & ICE > 0 & !is.na(EDAD) & EDAD > 0 & !is.na(SEXO),
      4.466 + 0.011 * (TyG)^3 + 3.239 * (log(ICE))^3 +
        0.319 * if_else(SEXO == "Male", 1, 0) + 0.594 * log(EDAD),
      NA_real_
    ),
    # FFMI = (peso - masa grasa) / talla^2  (== Tabla 1 y Supplementary Table 2)
    FFMI          = if_else(
      !is.na(PESO) & !is.na(BFM) & !is.na(TALLA_M) & TALLA_M > 0 & PESO > BFM,
      (PESO - BFM) / TALLA_M^2,
      NA_real_
    ),
    TyG_IMC       = if_else(!is.na(TyG) & !is.na(IMC), TyG * IMC, NA_real_),
    TyG_CINTURA   = if_else(!is.na(TyG) & !is.na(CINTURA), TyG * CINTURA, NA_real_),
    TyG_ICE       = if_else(!is.na(TyG) & !is.na(ICE), TyG * ICE, NA_real_),
    CMI           = if_else(!is.na(ICE) & !is.na(TG) & !is.na(HDL) & HDL > 0,
                            (TG / HDL) * ICE, NA_real_),
    LAP           = case_when(
      SEXO == "Male"   & !is.na(CINTURA) & CINTURA > 65 & !is.na(TG) ~ (CINTURA - 65) * TG,
      SEXO == "Female" & !is.na(CINTURA) & CINTURA > 58 & !is.na(TG) ~ (CINTURA - 58) * TG,
      TRUE ~ NA_real_
    ),
    VAI           = case_when(
      SEXO == "Male"   & !is.na(HDL) & HDL > 0 & !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (39.68 + 1.88 * IMC)) * (TG / 1.03) * (1.31 / HDL),
      SEXO == "Female" & !is.na(HDL) & HDL > 0 & !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (36.58 + 1.89 * IMC)) * (TG / 0.81) * (1.52 / HDL),
      TRUE ~ NA_real_
    ),
    VAI_AGE       = if_else(!is.na(VAI) & !is.na(EDAD), VAI * EDAD, NA_real_),
    MCMI          = if_else(
      !is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 &
        !is.na(HDL) & HDL > 0 & !is.na(ICE),
      log((TG * GLUCOSA) / HDL) * ICE, NA_real_
    ),
    METS_IR       = if_else(
      !is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 &
        !is.na(HDL) & HDL > 0 & !is.na(IMC) & IMC > 0,
      (log((2 * GLUCOSA) + TG) * IMC) / log(HDL), NA_real_
    )

  ) %>%

  # Misma poblacion analitica de la Tabla 2:
  # IMC >=18.5, sexo valido y ambas definiciones resolubles.
  filter(
    !is.na(ESTADO_PESO),
    !is.na(SEXO),
    !is.na(MetS_bin),
    !is.na(Zembic_bin)
  )

# -- Definicion de indices con seccion ------------------------------------------

indices_def <- tibble(
  var     = c("TG_HDL","CT_HDL","LDL_HDL","HDL_LDL","NO_HDL","AIP","TyG","LCI",
              "IMC","ICE","BRI","RFM","FMI","SMI","GRASA_MUSCULO","WWI","ABSI","C_INDEX","FFMI",
              "TyG_IMC","TyG_CINTURA","TyG_ICE","CMI","LAP","VAI","MCMI","METS_IR"),
  label   = c("TG/HDL ratio","TC/HDL ratio","LDL/HDL ratio","HDL/LDL ratio","Non-HDL cholesterol",
              "AIP","TyG index","LCI",
              "BMI","WHtR","BRI","RFM","FMI","SMI","Fat-to-muscle ratio","WWI","ABSI",
              "Conicity index","FFMI",
              "TyG-BMI","TyG-waist circumference","TyG-WHtR","CMI","LAP","VAI","MCMI","METS-IR"),
  seccion = c(rep("Biochemical", 8),
              rep("Anthropometric", 11),
              rep("Composite", 8))
)

# -- Estratos --------------------------------------------------------------------

estratos_list <- list(
  list(label = "Total",       df = datos),
  list(label = "Normal weight", df = datos %>% filter(ESTADO_PESO == "Normal weight")),
  list(label = "Overweight",    df = datos %>% filter(ESTADO_PESO == "Overweight")),
  list(label = "Obesity",       df = datos %>% filter(ESTADO_PESO == "Obesity"))
)

# -- Outcomes --------------------------------------------------------------------

outcomes_list <- list(
  list(var = "CVD",          label = "Cardiovascular disease (CVD)"),
  list(var = "HIGADO_GRASO", label = "Fatty liver disease (FLD)"),
  list(var = "ENF_RENAL",    label = "Chronic kidney disease (CKD)")
)

# -- Funcion: calcular AUC + IC 95% ---------------------------------------------

calc_auc_ic <- function(x_vec, y_vec) {
  df <- data.frame(x = x_vec, y = y_vec) %>%
    filter(!is.na(x), !is.na(y), is.finite(x))
  if (n_distinct(df$y) < 2 | nrow(df) < 20)
    return(tibble(AUC = NA_real_, CI_low = NA_real_, CI_high = NA_real_))
  roc_obj <- tryCatch(roc(df$y, df$x, quiet = TRUE, ci = TRUE), error = function(e) NULL)
  if (is.null(roc_obj))
    return(tibble(AUC = NA_real_, CI_low = NA_real_, CI_high = NA_real_))
  ci_vals <- tryCatch(ci.auc(roc_obj, method = "delong"), error = function(e) NULL)
  tibble(
    AUC     = round(as.numeric(auc(roc_obj)), 3),
    CI_low  = if (!is.null(ci_vals)) round(ci_vals[1], 3) else NA_real_,
    CI_high = if (!is.null(ci_vals)) round(ci_vals[3], 3) else NA_real_
  )
}

# -- Calcular tabla completa de AUCs --------------------------------------------

cat("Calculando AUCs...\n")

tabla_completa <- bind_rows(lapply(estratos_list, function(est) {
  bind_rows(lapply(outcomes_list, function(out) {
    bind_rows(lapply(1:nrow(indices_def), function(i) {
      res <- calc_auc_ic(est$df[[indices_def$var[i]]], est$df[[out$var]])
      tibble(
        Stratum = est$label,
        Outcome = out$label,
        var     = indices_def$var[i],
        label   = indices_def$label[i],
        AUC     = res$AUC,
        CI_low  = res$CI_low,
        CI_high = res$CI_high
      )
    }))
  }))
})) %>%
  mutate(
    Stratum = factor(Stratum, levels = c("Total", "Normal weight", "Overweight", "Obesity"))
  )

# -- TABLAS DE RESULTADOS (concordantes con la figura) ---------------------------
# Solo se imprimen (no se guardan). AUC de cada indice para discriminar cada outcome.

fmt_auc <- function(a, lo, hi) ifelse(is.na(a), "-", sprintf("%.3f (%.3f-%.3f)", a, lo, hi))

tabla_fig <- tabla_completa %>%
  left_join(indices_def %>% select(var, seccion), by = "var") %>%
  mutate(AUC_txt = fmt_auc(AUC, CI_low, CI_high))

orden_secc       <- c("Biochemical", "Anthropometric", "Composite")
outcomes_labels  <- sapply(outcomes_list, function(o) o$label)

# (1) Por outcome: indice x categoria de IMC (ordenado por AUC Overall, por seccion)
for (oc in outcomes_labels) {
  d_ov <- tabla_fig %>% filter(Outcome == oc, Stratum == "Total") %>%
    select(var, label, seccion, Overall = AUC_txt, AUC_ov = AUC)
  d_nw <- tabla_fig %>% filter(Outcome == oc, Stratum == "Normal weight") %>% select(var, NW = AUC_txt)
  d_ow <- tabla_fig %>% filter(Outcome == oc, Stratum == "Overweight")    %>% select(var, OW = AUC_txt)
  d_ob <- tabla_fig %>% filter(Outcome == oc, Stratum == "Obesity")       %>% select(var, OB = AUC_txt)

  wide <- d_ov %>%
    left_join(d_nw, by = "var") %>% left_join(d_ow, by = "var") %>% left_join(d_ob, by = "var") %>%
    arrange(factor(seccion, levels = orden_secc), desc(AUC_ov)) %>%
    select(Section = seccion, Index = label, Overall,
           `Normal weight` = NW, Overweight = OW, Obesity = OB)

  cat("\n=== AUC de indices para", oc, "(por categoria de IMC) ===\n")
  print(as.data.frame(wide), row.names = FALSE)
}

# (2) Top 6 indices por AUC en Overall, por outcome (para redactar)
for (oc in outcomes_labels) {
  cat("\n=== Top 6 indices por AUC (Overall) -", oc, "===\n")
  top <- tabla_fig %>%
    filter(Outcome == oc, Stratum == "Total", !is.na(AUC)) %>%
    arrange(desc(AUC)) %>% slice_head(n = 6) %>%
    select(Index = label, Section = seccion, AUC, CI_low, CI_high)
  print(as.data.frame(top), row.names = FALSE)
}

# -- Funcion: dot plot por outcome -----------------------------------------------

colores_str <- c(
  "Total"       = "black",
  "Normal weight" = "#2171B5",
  "Overweight"    = "#238B45",
  "Obesity"       = "#CB181D"
)
formas_str <- c(
  "Total"       = 18,   # diamante
  "Normal weight" = 16,   # circulo
  "Overweight"    = 17,   # triangulo
  "Obesity"       = 15    # cuadrado
)
offset_str <- c(
  "Total"       =  0.22,
  "Normal weight" =  0.07,
  "Overweight"    = -0.07,
  "Obesity"       = -0.22
)

# Rango comun del eje X (AUC) para los 3 outcomes (mismo en las 3 columnas).
# Se aplica con coord_cartesian: si un punto cae fuera, solo se recorta visual,
# no se elimina del calculo. Sube el techo aqui si quieres ver mas.
auc_lims   <- c(0.40, 0.80)
auc_breaks <- seq(auc_lims[1], auc_lims[2], by = 0.05)

# -- Funcion auxiliar: construir y_map con secciones ---------------------------
# Ordena por seccion (de arriba a abajo: Biochemical -> Anthropometric -> Composite)
# y dentro de cada seccion por AUC Overall descendente (mayor arriba, menor abajo)
# Agrega gap entre secciones

build_y_map <- function(df_overall, gap = 1.5) {
  sec_order <- c("Composite", "Anthropometric", "Biochemical")
  df_ordered <- df_overall %>%
    left_join(indices_def %>% select(var, seccion), by = "var") %>%
    mutate(seccion = factor(seccion, levels = sec_order)) %>%
    arrange(seccion, AUC)

  y_pos <- numeric(nrow(df_ordered))
  current_y <- 1
  current_sec <- df_ordered$seccion[1]

  for (i in seq_len(nrow(df_ordered))) {
    if (df_ordered$seccion[i] != current_sec) {
      current_y <- current_y + gap
      current_sec <- df_ordered$seccion[i]
    }
    y_pos[i] <- current_y
    current_y <- current_y + 1
  }

  df_ordered %>%
    mutate(y_base = y_pos) %>%
    select(var, seccion, y_base)
}

hacer_dotplot_outcome <- function(tabla, outcome_label) {

  df <- tabla %>% filter(Outcome == outcome_label)

  # Construir y_map con secciones y orden por AUC Overall
  df_overall <- df %>% filter(Stratum == "Total")
  y_map <- build_y_map(df_overall)

  # Anadir offset por estrato
  df_plot <- df %>%
    left_join(y_map, by = "var") %>%
    mutate(
      y_pos     = y_base + offset_str[as.character(Stratum)],
      Stratum   = factor(Stratum, levels = c("Total", "Normal weight", "Overweight", "Obesity")),
      CI_low_p  = pmax(CI_low,  auc_lims[1]),
      CI_high_p = pmin(CI_high, auc_lims[2])
    )

  # Etiquetas del eje Y (centro de cada indice)
  y_labels <- df_plot %>%
    group_by(var, label) %>%
    summarise(y_mid = mean(y_pos), .groups = "drop")

  # Posiciones y textos de etiquetas de seccion
  sec_labels <- y_map %>%
    group_by(seccion) %>%
    summarise(y_sec = max(y_base) + 0.7, .groups = "drop")

  # Lineas separadoras entre secciones
  sep_lines <- y_map %>%
    group_by(seccion) %>%
    summarise(y_max = max(y_base), .groups = "drop") %>%
    arrange(seccion) %>%
    filter(row_number() < n()) %>%
    mutate(y_sep = y_max + 0.75)

  x_min <- auc_lims[1]

  ggplot(df_plot, aes(x = AUC, y = y_pos,
                      color = Stratum, shape = Stratum)) +
    geom_vline(xintercept = 0.5, linetype = "dashed",
               color = "gray60", linewidth = 0.5) +
    geom_hline(data = sep_lines, aes(yintercept = y_sep),
               color = "gray75", linewidth = 0.4, linetype = "solid",
               inherit.aes = FALSE) +
    geom_errorbar(orientation = "y", aes(xmin = CI_low_p, xmax = CI_high_p),
                   width = 0.08, linewidth = 0.5, na.rm = TRUE) +
    geom_point(aes(size = Stratum), na.rm = TRUE) +
    annotate("text",
             x = -Inf, y = sec_labels$y_sec,
             label = as.character(sec_labels$seccion),
             hjust = 1, vjust = 0.5, size = 2.8, fontface = "bold",
             color = "gray30") +
    scale_size_manual(values = c("Total" = 3, "Normal weight" = 2.2,
                                 "Overweight" = 2.2, "Obesity" = 2.2),
                      guide = "none") +
    scale_color_manual(values = colores_str, name = "BMI category") +
    scale_shape_manual(values = formas_str,  name = "BMI category") +
    scale_x_continuous(
      breaks = auc_breaks,
      labels = function(x) sprintf("%.2f", x)
    ) +
    coord_cartesian(xlim = auc_lims, clip = "off") +
    scale_y_continuous(
      breaks = y_labels$y_mid,
      labels = y_labels$label
    ) +
    labs(
      title = outcome_label,
      x     = "AUC (95% CI)",
      y     = NULL
    ) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title    = element_text(face = "bold", size = 12,
                                   hjust = 0.5, margin = margin(b = 8)),
      axis.text.x   = element_text(size = 8,  color = "gray20"),
      axis.text.y   = element_text(size = 8,  color = "gray20"),
      axis.title.x  = element_text(size = 9,  margin = margin(t = 6)),
      legend.title  = element_text(face = "bold", size = 9),
      legend.text   = element_text(size = 8),
      legend.position = "bottom",
      panel.grid.major.x = element_line(color = "gray92", linewidth = 0.3),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      plot.background    = element_rect(fill = "white", color = NA),
      panel.background   = element_rect(fill = "white", color = NA),
      plot.margin        = margin(15, 20, 15, 50)
    )
}

# -- Imprimir 3 graficas ---------------------------------------------------------

for (out in outcomes_list) {
  print(hacer_dotplot_outcome(tabla_completa, out$label))
}

# -- Grafica combinada: 3 paneles (uno por outcome) con facet_wrap ---------------

# Etiquetas cortas para los recuadros (strips) de la figura combinada
etiquetas_outcome_corto <- c(
  "Cardiovascular disease (CVD)" = "CVD",
  "Fatty liver disease (FLD)"    = "FLD",
  "Chronic kidney disease (CKD)" = "CKD"
)

hacer_dotplot_combinado <- function(tabla) {

  # Usar y_map con secciones basado en AUC Overall de CVD
  df_overall_cvd <- tabla %>%
    filter(Stratum == "Total", Outcome == outcomes_list[[1]]$label)
  y_map <- build_y_map(df_overall_cvd)

  # Separadores y etiquetas de seccion
  # y_sec: se separa mas del indice superior de su seccion (antes 0.7)
  sec_labels <- y_map %>%
    group_by(seccion) %>%
    summarise(y_sec = max(y_base) + 1.15, .groups = "drop")

  # La linea separadora se sube para quedar por encima de la etiqueta (antes 0.75)
  sep_lines <- y_map %>%
    group_by(seccion) %>%
    summarise(y_max = max(y_base), .groups = "drop") %>%
    arrange(seccion) %>%
    filter(row_number() < n()) %>%
    mutate(y_sep = y_max + 1.45)

  # Anadir posiciones al dataframe completo
  df_plot <- tabla %>%
    left_join(y_map, by = "var") %>%
    mutate(
      y_pos     = y_base + offset_str[as.character(Stratum)],
      Stratum   = factor(Stratum, levels = c("Total", "Normal weight", "Overweight", "Obesity")),
      Outcome   = factor(Outcome, levels = sapply(outcomes_list, `[[`, "label")),
      CI_low_p  = pmax(CI_low,  auc_lims[1]),
      CI_high_p = pmin(CI_high, auc_lims[2])
    )

  y_labels <- df_plot %>%
    group_by(var, label) %>%
    summarise(y_mid = mean(y_pos), .groups = "drop")

  x_min <- auc_lims[1]

  # Etiquetas de seccion solo en el primer panel (primer outcome)
  primer_outcome <- levels(df_plot$Outcome)[1]
  sec_text_df <- sec_labels %>%
    mutate(
      Outcome = factor(primer_outcome, levels = levels(df_plot$Outcome)),
      x       = x_min + 0.001,
      label   = as.character(seccion)
    )

  ggplot(df_plot, aes(x = AUC, y = y_pos,
                      color = Stratum, shape = Stratum)) +
    geom_vline(xintercept = 0.5, linetype = "dashed",
               color = "gray60", linewidth = 0.4) +
    geom_hline(data = sep_lines, aes(yintercept = y_sep),
               color = "gray75", linewidth = 0.35, linetype = "solid",
               inherit.aes = FALSE) +
    geom_errorbar(orientation = "y", aes(xmin = CI_low_p, xmax = CI_high_p),
                   width = 0.10, linewidth = 0.5, na.rm = TRUE) +
    geom_point(aes(size = Stratum), na.rm = TRUE) +
    geom_text(data = sec_text_df,
              aes(y = y_sec, label = label), x = -Inf,
              hjust = 1, size = 3.9, fontface = "bold",
              color = "gray30", inherit.aes = FALSE) +
    facet_wrap(~ Outcome, nrow = 1, scales = "fixed",
               strip.position = "bottom",
               labeller = as_labeller(etiquetas_outcome_corto)) +
    scale_size_manual(values = c("Total" = 2.8, "Normal weight" = 2.1,
                                 "Overweight" = 2.1, "Obesity" = 2.1),
                      guide = "none") +
    scale_color_manual(values = colores_str, name = "BMI category") +
    scale_shape_manual(values = formas_str,  name = "BMI category") +
    scale_x_continuous(
      breaks = seq(auc_lims[1], auc_lims[2], by = 0.10),
      labels = function(x) sprintf("%.2f", x)
    ) +
    coord_cartesian(xlim = auc_lims, clip = "off") +
    scale_y_continuous(
      breaks = y_labels$y_mid,
      labels = y_labels$label
    ) +
    labs(
      title = NULL,
      x     = "AUC (95% CI)",
      y     = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title         = element_blank(),
      strip.text         = element_text(face = "bold", size = 12, color = "gray20"),
      strip.background   = element_rect(fill = "gray95", color = NA),
      strip.placement    = "outside",
      axis.text.x        = element_text(size = 10, color = "gray20"),
      axis.text.y        = element_text(size = 10.5, color = "gray20"),
      axis.title.x       = element_text(size = 11, margin = margin(t = 6)),
      legend.title       = element_text(face = "bold", size = 11.5),
      legend.text        = element_text(size = 11),
      legend.position    = "bottom",
      panel.spacing.x    = unit(18, "pt"),
      panel.grid.major.x = element_line(color = "gray92", linewidth = 0.3),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      plot.background    = element_rect(fill = "white", color = NA),
      panel.background   = element_rect(fill = "white", color = NA),
      plot.margin        = margin(10, 10, 10, 45)
    )
}

print(hacer_dotplot_combinado(tabla_completa))

# -- Figura 4 (combinada) ------------------------------------------------------
figura_4 <- hacer_dotplot_combinado(tabla_completa)
print(figura_4)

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

guardar_figura(figura_4, "Figure_4", ancho = 9, alto = 10)
