############################################################
# FIGURA 5 (v2) - GRADIENTE DE RIESGO POR FENOTIPO
# ----------------------------------------------------------
# Mensaje: dentro de cada fenotipo, el indice marca un gradiente
# de riesgo del outcome, y la PENDIENTE de ese gradiente cambia
# entre fenotipos (interaccion indice x fenotipo).
#
# Diseno acordado:
#  - Curvas de probabilidad predicha, SOLO 6 fenotipos
#    (MHNW, MUHNW, MHOW, MUHOW, MHO, MUHO). Sin curvas "overall".
#  - UN solo modelo por par indice x outcome:
#        outcome ~ z_indice * fenotipo + Edad + Sexo
#    (todos los modelos se ajustan por Edad + Sexo; ya no quedan indices
#     con la edad embebida tras eliminar TIMI, METS-VF y VAI x age)
#    De ahi salen: las 6 curvas, la OR del indice por 1 DE dentro
#    de cada fenotipo, y el p GLOBAL de interaccion (test LRT).
#  - Top-3 indices por outcome elegidos por RANKING PURO de AUC
#    (DeLong), de forma programatica. La AUC indice~outcome no
#    depende de la definicion, asi que los mismos 9 indices se
#    usan para Empirically derived (principal) y para Conventional (suplemento).
#  - Tabla de gradiente: OR del indice por DE en cada fenotipo +
#    p global de interaccion + contrastes dirigidos de PENDIENTE
#    (MHNW vs MUHNW, MHOW vs MUHOW, MHO vs MUHO, y MH-overall vs
#    MUH-overall) con correccion de Holm.
#  - CKD se marca como FRAGIL (pocos eventos).
#
# NOTA: las definiciones Conventional y Empirically derived replican exactamente el
# pipeline final utilizado en la Tabla 2 y en las Figuras 1-4.
#
# EDICION: se eliminaron los indices con edad en su formula: TIMI, METS-VF
# y VAI x age (VAI_AGE). MCMI se conserva.
#
# CORRECCION 06/07/2026:
# Edad homologada con Tabla 2 y Supplementary Table 2:
#   Edad = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
#
# CORRECCION 22/09/2026:
# FFMI calculado como (peso - BFM) / talla^2, igual que la Tabla 1, la
# Figura 4 y la Supplementary Table 2 (antes: suma de masa libre de grasa
# segmentaria).
#
# R 4.5.3.
############################################################

# -- Paquetes --------------------------------------------------------------------
pkgs <- c("dplyr","readr","stringr","tidyr","pROC","ggplot2",
          "ggrepel","patchwork","emmeans")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
invisible(lapply(pkgs, library, character.only = TRUE))

# Ruta al archivo de cuestionario de oriGen (solicitar acceso; ver README).
ruta_base       <- "path/to/CUESTIONARIO_oriGen-100k_v1.tsv"
ANIO_REFERENCIA <- 2025L       # igual que Tabla 2 y Supplementary Table 2
mostrar_ic      <- FALSE        # TRUE = banda de IC 95% tenue bajo cada curva
# Este script SOLO visualiza: imprime las figuras y tablas en R. No guarda nada.

base <- read_tsv(ruta_base, show_col_types = FALSE)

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
  dplyr::case_when(
    y %in% c("TRUE","VERDADERO","SI","1","YES") ~ 1L,
    y %in% c("FALSE","FALSO","NO","0")               ~ 0L,
    TRUE                                             ~ NA_integer_
  )
}

# Limpieza por rango fisiologico: fuera de [lo, hi] -> NA. Mismo criterio que el
# resto de scripts (Tabla 1, Figuras 1 y 3).
clip_rango <- function(x, lo, hi) dplyr::if_else(!is.na(x) & x >= lo & x <= hi, x, NA_real_)

############################################################
# 1. PREPARACION DE DATOS: indices + definiciones + fenotipos
############################################################

datos <- base %>%
  transmute(
    # Fuentes de edad, igual que Tabla 2 y Supplementary Table 2
    EDAD_REGISTRO_RAW = suppressWarnings(as.numeric(PARTICIPANTE.EDAD_REGISTRO)),
    ANIO_NACIMIENTO   = suppressWarnings(as.numeric(PARTICIPANTE.YYYY_NACIMIENTO)),
    EDAD_INBODY_RAW   = suppressWarnings(as.numeric(INBODY.Age)),
    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    Sexo = dplyr::case_when(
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
    ICC       = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    TG        = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    HDL       = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    LDL       = suppressWarnings(as.numeric(METABOLICOS.LDL)),
    CT        = suppressWarnings(as.numeric(METABOLICOS.COLESTEROL)),
    TAS       = suppressWarnings(as.numeric(METABOLICOS.SISTOLICA)),
    TAD       = suppressWarnings(as.numeric(METABOLICOS.DIASTOLICA)),
    AYUNO_HORAS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSA   = if_else(AYUNO_HORAS >= 8,
                        suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)), NA_real_),
    BFM    = suppressWarnings(as.numeric(INBODY.BFM_Body_Fat_Mass)),
    SMM    = suppressWarnings(as.numeric(INBODY.SMM_Skeletal_Muscle_Mass)),
    # Diagnostico y tratamiento glucemico
    diabetes           = safe_bool(HISTORIA_MEDICA.DIABETES),
    diabetes_tipo1     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO1),
    diabetes_tipo2     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO2),
    pastillas_glucosa  = safe_bool(HISTORIA_MEDICA.PASTILL_CONTROL_AZUCAR),
    insulina_glucosa   = safe_bool(HISTORIA_MEDICA.INSULINA_CONTROL_AZUCAR),
    tratamiento_azucar = safe_bool(HISTORIA_MEDICA.TRATAMIENTO_AZUCAR),

    # Tratamientos empleados en Conventional y Empirically derived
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
    EDAD_NACIMIENTO = if_else(
      !is.na(ANIO_NACIMIENTO) &
        ANIO_NACIMIENTO >= 1900 &
        ANIO_NACIMIENTO <= ANIO_REFERENCIA,
      as.numeric(ANIO_REFERENCIA - ANIO_NACIMIENTO),
      NA_real_
    ),

    EDAD_REGISTRO   = clip_rango(EDAD_REGISTRO_RAW, 18, 110),
    EDAD_NACIMIENTO = clip_rango(EDAD_NACIMIENTO,   18, 110),
    EDAD_INBODY     = clip_rango(EDAD_INBODY_RAW,   18, 110),

    # Edad final homologada con Tabla 2 y Supplementary Table 2
    Edad = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
  ) %>%
  # -- LIMPIEZA: valores fuera de rango fisiologico -> NA (antes de todo) ----------
  mutate(
    PESO     = clip_rango(PESO,     30,  300),
    TALLA_CM = clip_rango(TALLA_CM, 130,  220),
    TALLA_M  = clip_rango(TALLA_M,  1.30, 2.20),
    IMC      = clip_rango(IMC,      12,   70),
    CINTURA  = clip_rango(CINTURA,  50,  200),
    ICC      = clip_rango(ICC,     0.6,  1.5),
    GLUCOSA  = clip_rango(GLUCOSA,  40,  600),
    TG       = clip_rango(TG,       20, 2000),
    CT       = clip_rango(CT,       50,  500),
    HDL      = clip_rango(HDL,      10,  150),
    LDL      = clip_rango(LDL,      10,  400),
    TAS      = clip_rango(TAS,      70,  260),
    TAD      = clip_rango(TAD,      40,  160),
    SMM      = clip_rango(SMM,       5,   70),
    BFM      = clip_rango(BFM,       2,  120)
  ) %>%
  mutate(
    # -- Outcomes ----------------------------------------------------------------
    # 1 si cualquiera de las fuentes es positiva;
    # 0 si ninguna es positiva y al menos una es evaluable;
    # NA solo si todas las fuentes estan ausentes/no interpretables.
    CVD = dplyr::case_when(
      cvd_1 == 1L | cvd_2 == 1L | cvd_3 == 1L |
        cvd_4 == 1L | cvd_5 == 1L | cvd_6 == 1L ~ 1L,
      !is.na(cvd_1) | !is.na(cvd_2) | !is.na(cvd_3) |
        !is.na(cvd_4) | !is.na(cvd_5) | !is.na(cvd_6) ~ 0L,
      TRUE ~ NA_integer_
    ),

    FLD = dplyr::case_when(
      higado_raw == 1L ~ 1L,
      higado_raw == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),

    CKD = dplyr::case_when(
      renal_1 == 1L | renal_2 == 1L | renal_3 == 1L | renal_4 == 1L ~ 1L,
      !is.na(renal_1) | !is.na(renal_2) |
        !is.na(renal_3) | !is.na(renal_4) ~ 0L,
      TRUE ~ NA_integer_
    ),

    ESTADO_PESO = dplyr::case_when(
      IMC >= 18.5 & IMC < 25 ~ "NW",
      IMC >= 25   & IMC < 30 ~ "OW",
      IMC >= 30               ~ "OB",
      TRUE                    ~ NA_character_
    ),

    # -- 26 indices cardiometabolicos (identicos a Figura 3, sin TIMI, METS-VF ni VAI x age) --
    TG_HDL  = TG / HDL,
    CT_HDL  = CT / HDL,
    LDL_HDL = LDL / HDL,
    HDL_LDL = HDL / LDL,
    NO_HDL  = CT - HDL,
    AIP     = log10(TG / HDL),
    TyG     = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0,
                      log((TG * GLUCOSA) / 2), NA_real_),
    LCI     = if_else(!is.na(HDL) & HDL > 0 & !is.na(CT) & !is.na(TG) & !is.na(LDL),
                      (CT * TG * LDL) / HDL, NA_real_),
    ICE     = if_else(!is.na(CINTURA) & !is.na(TALLA_CM) & TALLA_CM >= 130 & TALLA_CM <= 220,
                      CINTURA / TALLA_CM, NA_real_),
    BRI     = if_else(!is.na(CINTURA) & !is.na(TALLA_CM) & TALLA_CM > 0,
                      364.2 - 365.5 * sqrt(pmax(0, 1 - ((CINTURA/(2*pi))^2 / ((TALLA_CM/2)^2)))),
                      NA_real_),
    RFM     = dplyr::case_when(
      Sexo == "Male"   & !is.na(TALLA_M) & !is.na(CINTURA) & CINTURA > 0 ~ 64 - 20 * (TALLA_M / (CINTURA / 100)),
      Sexo == "Female" & !is.na(TALLA_M) & !is.na(CINTURA) & CINTURA > 0 ~ 76 - 20 * (TALLA_M / (CINTURA / 100)),
      TRUE ~ NA_real_
    ),
    FMI     = if_else(!is.na(BFM) & !is.na(TALLA_M) & TALLA_M >= 1.30 & TALLA_M <= 2.20,
                      BFM / TALLA_M^2, NA_real_),
    SMI     = if_else(!is.na(SMM) & !is.na(TALLA_M) & TALLA_M >= 1.30 & TALLA_M <= 2.20,
                      SMM / TALLA_M^2, NA_real_),
    GRASA_MUSCULO = if_else(!is.na(BFM) & !is.na(SMM) & SMM > 0, BFM / SMM, NA_real_),
    WWI     = if_else(!is.na(CINTURA) & !is.na(PESO) & PESO > 0, CINTURA / sqrt(PESO), NA_real_),
    ABSI    = if_else(!is.na(IMC) & IMC > 0 & !is.na(TALLA_M) & TALLA_M > 0 & !is.na(CINTURA),
                      CINTURA / (IMC^(2/3) * TALLA_M^(1/2)), NA_real_),
    C_INDEX = if_else(!is.na(PESO) & PESO > 0 & !is.na(TALLA_M) & TALLA_M > 0 & !is.na(CINTURA),
                      (CINTURA / 100) / (0.109 * sqrt(PESO / TALLA_M)), NA_real_),
    # FFMI = (peso - masa grasa) / talla^2  (== Tabla 1, Figura 4 y Supplementary Table 2)
    FFMI    = if_else(!is.na(PESO) & !is.na(BFM) & !is.na(TALLA_M) & TALLA_M > 0 & PESO > BFM,
                      (PESO - BFM) / TALLA_M^2, NA_real_),
    TyG_IMC     = if_else(!is.na(TyG) & !is.na(IMC), TyG * IMC, NA_real_),
    TyG_CINTURA = if_else(!is.na(TyG) & !is.na(CINTURA), TyG * CINTURA, NA_real_),
    TyG_ICE     = if_else(!is.na(TyG) & !is.na(ICE), TyG * ICE, NA_real_),
    CMI     = if_else(!is.na(ICE) & !is.na(TG) & !is.na(HDL) & HDL > 0, (TG / HDL) * ICE, NA_real_),
    LAP     = dplyr::case_when(
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA > 65 & !is.na(TG) ~ (CINTURA - 65) * TG,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA > 58 & !is.na(TG) ~ (CINTURA - 58) * TG,
      TRUE ~ NA_real_
    ),
    VAI     = dplyr::case_when(
      Sexo == "Male"   & !is.na(HDL) & HDL > 0 & !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (39.68 + 1.88 * IMC)) * (TG / 1.03) * (1.31 / HDL),
      Sexo == "Female" & !is.na(HDL) & HDL > 0 & !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (36.58 + 1.89 * IMC)) * (TG / 0.81) * (1.52 / HDL),
      TRUE ~ NA_real_
    ),
    MCMI    = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 & !is.na(HDL) & HDL > 0 & !is.na(ICE),
                      log((TG * GLUCOSA) / HDL) * ICE, NA_real_),
    METS_IR = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 & !is.na(HDL) & HDL > 0 & !is.na(IMC) & IMC > 0,
                      (log((2 * GLUCOSA) + TG) * IMC) / log(HDL), NA_real_),


    # -------------------------------------------------------------------------
    # DEFINICIONES DE SALUD METABOLICA
    # Pipeline final de la Tabla 2, incluida la edad homologada.
    #
    # 1 = criterio alterado/presente
    # 0 = ninguna opcion positiva y al menos una opcion evaluable
    # NA = todas las opciones del criterio ausentes/no interpretables
    # -------------------------------------------------------------------------

    # Tratamiento hipoglucemiante
    tratamiento_glucosa = dplyr::case_when(
      pastillas_glucosa == 1L |
        insulina_glucosa == 1L |
        tratamiento_azucar == 1L ~ 1L,

      !is.na(pastillas_glucosa) |
        !is.na(insulina_glucosa) |
        !is.na(tratamiento_azucar) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # ===================== EMPIRICALLY DERIVED =====================

    # 1) Diabetes mellitus autorreportada
    empirically_derived_diabetes = dplyr::case_when(
      diabetes == 1L ~ 1L,
      diabetes == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),

    # 2) TAS >=130 mmHg o tratamiento antihipertensivo
    empirically_derived_presion = dplyr::case_when(
      (!is.na(TAS) & TAS >= 130) |
        medicamento_presion == 1L ~ 1L,

      !is.na(TAS) |
        !is.na(medicamento_presion) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # 3) ICC >=0.95 en mujeres o >=1.03 en hombres
    empirically_derived_icc = dplyr::case_when(
      Sexo == "Female" & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      Sexo == "Female" & !is.na(ICC) & ICC < 0.95  ~ 0L,
      Sexo == "Male"   & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      Sexo == "Male"   & !is.na(ICC) & ICC < 1.03  ~ 0L,
      TRUE ~ NA_integer_
    ),

    empirically_derived_componentes_validos = rowSums(!is.na(cbind(
      empirically_derived_diabetes,
      empirically_derived_presion,
      empirically_derived_icc
    ))),

    empirically_derived_n = if_else(
      empirically_derived_componentes_validos == 3L,
      empirically_derived_diabetes + empirically_derived_presion + empirically_derived_icc,
      NA_integer_
    ),

    empirically_derived_mh = dplyr::case_when(
      !is.na(empirically_derived_n) & empirically_derived_n == 0L ~ "MH",
      !is.na(empirically_derived_n) & empirically_derived_n >= 1L ~ "MUH",
      TRUE ~ NA_character_
    ),

    # ========================= CONVENTIONAL =========================

    # 1) Cintura >=90 cm en hombres o >=80 cm en mujeres
    conventional_cintura = dplyr::case_when(
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA < 90  ~ 0L,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA < 80  ~ 0L,
      TRUE ~ NA_integer_
    ),

    # 2) TG >=150 mg/dL o tratamiento hipolipemiante
    conventional_tg = dplyr::case_when(
      (!is.na(TG) & TG >= 150) |
        med_lipidos_bin == 1L ~ 1L,

      !is.na(TG) |
        !is.na(med_lipidos_bin) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # 3) HDL bajo segun sexo o tratamiento hipolipemiante
    conventional_hdl = dplyr::case_when(
      (Sexo == "Male"   & !is.na(HDL) & HDL < 40) |
        (Sexo == "Female" & !is.na(HDL) & HDL < 50) |
        med_lipidos_bin == 1L ~ 1L,

      !is.na(HDL) |
        !is.na(med_lipidos_bin) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # 4) TAS >=130, TAD >=85 o tratamiento antihipertensivo
    conventional_presion = dplyr::case_when(
      (!is.na(TAS) & TAS >= 130) |
        (!is.na(TAD) & TAD >= 85) |
        medicamento_presion == 1L ~ 1L,

      !is.na(TAS) |
        !is.na(TAD) |
        !is.na(medicamento_presion) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # 5) Criterio glucemico ampliado:
    # cualquiera positiva basta, independientemente del resto.
    conventional_glucosa = dplyr::case_when(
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

    conventional_componentes_validos = rowSums(!is.na(cbind(
      conventional_cintura,
      conventional_tg,
      conventional_hdl,
      conventional_presion,
      conventional_glucosa
    ))),

    conventional_n = if_else(
      conventional_componentes_validos == 5L,
      conventional_cintura + conventional_tg + conventional_hdl +
        conventional_presion + conventional_glucosa,
      NA_integer_
    ),

    conventional_mh = dplyr::case_when(
      !is.na(conventional_n) & conventional_n <= 1L ~ "MH",
      !is.na(conventional_n) & conventional_n >= 2L ~ "MUH",
      TRUE ~ NA_character_
    ),

    # -- 6 fenotipos por definicion ----------------------------------------------
    pheno6_empirically_derived = dplyr::case_when(
      empirically_derived_mh == "MH"  & ESTADO_PESO == "NW" ~ "MHNW",
      empirically_derived_mh == "MUH" & ESTADO_PESO == "NW" ~ "MUHNW",
      empirically_derived_mh == "MH"  & ESTADO_PESO == "OW" ~ "MHOW",
      empirically_derived_mh == "MUH" & ESTADO_PESO == "OW" ~ "MUHOW",
      empirically_derived_mh == "MH"  & ESTADO_PESO == "OB" ~ "MHO",
      empirically_derived_mh == "MUH" & ESTADO_PESO == "OB" ~ "MUHO",
      TRUE ~ NA_character_
    ),

    pheno6_conventional = dplyr::case_when(
      conventional_mh == "MH"  & ESTADO_PESO == "NW" ~ "MHNW",
      conventional_mh == "MUH" & ESTADO_PESO == "NW" ~ "MUHNW",
      conventional_mh == "MH"  & ESTADO_PESO == "OW" ~ "MHOW",
      conventional_mh == "MUH" & ESTADO_PESO == "OW" ~ "MUHOW",
      conventional_mh == "MH"  & ESTADO_PESO == "OB" ~ "MHO",
      conventional_mh == "MUH" & ESTADO_PESO == "OB" ~ "MUHO",
      TRUE ~ NA_character_
    ),

    Sexo = factor(Sexo, levels = c("Female","Male"))
  ) %>%

  # Misma poblacion analitica de la Tabla 2:
  # IMC >=18.5, sexo valido y ambas definiciones resolubles.
  filter(
    !is.na(ESTADO_PESO),
    !is.na(Sexo),
    !is.na(conventional_mh),
    !is.na(empirically_derived_mh)
  )

cat("N total analitico:", nrow(datos), "\n")

############################################################
# 2. CONFIGURACION GENERAL
############################################################

# Catalogo de los 26 indices (var -> etiqueta legible)
indices_def <- tibble::tribble(
  ~var,            ~label,
  "TG_HDL",        "TG/HDL ratio",
  "CT_HDL",        "TC/HDL ratio",
  "LDL_HDL",       "LDL/HDL ratio",
  "HDL_LDL",       "HDL/LDL ratio",
  "NO_HDL",        "Non-HDL cholesterol",
  "AIP",           "AIP",
  "TyG",           "TyG index",
  "LCI",           "LCI",
  "ICE",           "WHtR",
  "BRI",           "BRI",
  "RFM",           "RFM",
  "FMI",           "Fat mass index (FMI)",
  "SMI",           "SMI",
  "GRASA_MUSCULO", "Fat-to-muscle ratio",
  "WWI",           "WWI",
  "ABSI",          "ABSI",
  "C_INDEX",       "Conicity index",
  "FFMI",          "FFMI",
  "TyG_IMC",       "TyG-BMI",
  "TyG_CINTURA",   "TyG-waist circumference",
  "TyG_ICE",       "TyG-WHtR",
  "CMI",           "CMI",
  "LAP",           "LAP",
  "VAI",           "VAI",
  "MCMI",          "MCMI",
  "METS_IR",       "METS-IR"
)

outcomes_def <- tibble::tribble(
  ~var,  ~label,                       ~fragil,
  "CVD", "Cardiovascular disease (CVD)", FALSE,
  "FLD", "Fatty liver disease (FLD)",    FALSE,
  "CKD", "Chronic kidney disease (CKD)", TRUE
)

# Colores fijos para los 6 fenotipos (consistentes en los 9 paneles)
colores_6 <- c(
  "MHNW"  = "#2166AC", "MUHNW"  = "#92C5DE",
  "MHOW"  = "#4DAC26", "MUHOW" = "#B8E186",
  "MHO"   = "#D6604D", "MUHO"  = "#F4A582"
)
orden_6 <- c("MHNW","MUHNW","MHOW","MUHOW","MHO","MUHO")
# Pares dirigidos MH vs MUH dentro de cada categoria de IMC
pares_bmi <- list(c("MHNW","MUHNW"), c("MHOW","MUHOW"), c("MHO","MUHO"))

# Indices excluidos de la SELECCION top-3 (no del calculo de indices).
#  - Ninguno: TIMI fue eliminado del estudio, asi que ya no hay indices que
#    excluir del ranking. Se deja el vector (vacio) para no romper el resto
#    del codigo, que lo sigue referenciando.
# NOTA: RFM queda elegible para la figura y entra en la tabla. Si su gradiente
#   resulta inestable por colinealidad con el IMC, el script lo marca solo en
#   la columna 'inestable'.
indices_excluir <- character(0)

# Indices que YA llevan la edad embebida en su formula: se ajustan solo por
# sexo para no contar la edad dos veces. Tras eliminar METS-VF, TIMI y
# VAI x age, ya no queda ninguno; todos los modelos se ajustan por Edad + Sexo.
indices_edad_embebida <- character(0)

############################################################
# 3. TOP-3 INDICES POR OUTCOME (AUC DeLong, ranking puro)
#    Independiente de la definicion de salud metabolica.
############################################################

calc_auc <- function(x_vec, y_vec) {
  d <- data.frame(x = x_vec, y = y_vec)
  d <- d[is.finite(d$x) & !is.na(d$y), ]
  if (length(unique(d$y)) < 2 || nrow(d) < 20) return(NA_real_)
  ro <- tryCatch(pROC::roc(d$y, d$x, quiet = TRUE), error = function(e) NULL)
  if (is.null(ro)) return(NA_real_)
  as.numeric(pROC::auc(ro))
}

cat("\nCalculando AUC de los 26 indices por outcome (para fijar top-3)...\n")

auc_tab <- bind_rows(lapply(outcomes_def$var, function(ov) {
  bind_rows(lapply(seq_len(nrow(indices_def)), function(i) {
    a <- calc_auc(datos[[indices_def$var[i]]], datos[[ov]])
    # AUC se interpreta como capacidad de "subir" el riesgo; si el indice
    # discrimina al reves (AUC < 0.5) su informacion es igual de fuerte:
    # usamos max(AUC, 1-AUC) solo para el RANKING de seleccion.
    tibble(outcome = ov, var = indices_def$var[i],
           label = indices_def$label[i],
           auc = a, auc_rank = ifelse(is.na(a), NA_real_, max(a, 1 - a)))
  }))
}))

top3 <- auc_tab %>%
  filter(!is.na(auc_rank), !var %in% indices_excluir) %>%
  group_by(outcome) %>%
  slice_max(auc_rank, n = 3, with_ties = FALSE) %>%
  mutate(rank = row_number()) %>%
  ungroup() %>%
  arrange(match(outcome, outcomes_def$var), rank)

if (length(indices_excluir))
  cat("\nIndices excluidos de la seleccion:", paste(indices_excluir, collapse = ", "), "\n")
cat("\nTop-3 indices por outcome (por AUC):\n")
print(top3 %>% select(outcome, rank, label, auc))

############################################################
# 4. NUCLEO: modelo de interaccion por par indice x outcome
#    Devuelve curvas + pendientes (OR/DE) + p interaccion global
############################################################

analizar_par <- function(df, idx_var, idx_label, out_var, pheno_var) {

  usar_edad <- !idx_var %in% indices_edad_embebida   # edad embebida -> solo sexo

  d <- df %>%
    transmute(
      out   = .data[[out_var]],
      idx   = .data[[idx_var]],
      pheno = .data[[pheno_var]],
      Edad, Sexo
    ) %>%
    filter(is.finite(idx), !is.na(out), !is.na(pheno), !is.na(Edad), !is.na(Sexo))

  # Mantener solo fenotipos con minimos razonables (>=30 obs y >=5 eventos)
  ok <- d %>% group_by(pheno) %>%
    summarise(n = n(), ev = sum(out == 1), .groups = "drop") %>%
    filter(n >= 30, ev >= 5) %>% pull(pheno)
  d <- d %>% filter(pheno %in% ok)
  if (n_distinct(d$pheno) < 2) return(NULL)

  d$pheno <- factor(d$pheno, levels = orden_6[orden_6 %in% ok])

  # Estandarizar el indice -> OR por 1 DE
  mu <- mean(d$idx); sdv <- sd(d$idx)
  if (!is.finite(sdv) || sdv == 0) return(NULL)
  d$z_idx <- (d$idx - mu) / sdv

  rhs_cov <- if (usar_edad) "Edad + Sexo" else "Sexo"
  f_full <- as.formula(paste("out ~ z_idx * pheno +", rhs_cov))
  f_red  <- as.formula(paste("out ~ z_idx + pheno +", rhs_cov))

  m_full <- tryCatch(glm(f_full, data = d, family = binomial()), error = function(e) NULL)
  m_red  <- tryCatch(glm(f_red,  data = d, family = binomial()), error = function(e) NULL)
  if (is.null(m_full) || is.null(m_red)) return(NULL)

  # p GLOBAL de interaccion (test de razon de verosimilitud)
  p_int <- tryCatch(anova(m_red, m_full, test = "LRT")[["Pr(>Chi)"]][2],
                    error = function(e) NA_real_)

  # Pendiente del indice (log-odds por DE) dentro de cada fenotipo
  emt <- tryCatch(emmeans::emtrends(m_full, ~ pheno, var = "z_idx"),
                  error = function(e) NULL)
  if (is.null(emt)) return(NULL)
  emt_s <- as.data.frame(summary(emt, infer = c(TRUE, TRUE)))
  trend_col <- grep("\\.trend$", names(emt_s), value = TRUE)[1]
  slopes <- tibble(
    indice = idx_label, outcome = out_var, pheno = as.character(emt_s$pheno),
    slope  = emt_s[[trend_col]],
    OR     = exp(emt_s[[trend_col]]),
    OR_low = exp(emt_s$asymp.LCL), OR_high = exp(emt_s$asymp.UCL),
    p_int_global = p_int
  ) %>%
    # Marca de inestabilidad: IC que abarca >3 ordenes de magnitud o no finito,
    # o bien OR por DE fuera de rango plausible (colinealidad/inflacion).
    mutate(inestable = !is.finite(OR_low) | !is.finite(OR_high) |
             (OR_high / OR_low) > 1000 | OR > 10 | OR < 0.1)
  if (any(slopes$inestable))
    cat("   [aviso] separacion en:", idx_label, "/", out_var, "->",
        paste(slopes$pheno[slopes$inestable], collapse = ", "), "\n")

  # Contrastes dirigidos de PENDIENTE (diferencia de slopes) via vcov del emmGrid
  V   <- as.matrix(vcov(emt))
  est <- emt_s[[trend_col]]; names(est) <- as.character(emt_s$pheno)
  rownames(V) <- colnames(V) <- as.character(emt_s$pheno)
  contraste <- function(a, b) {
    if (!(a %in% names(est)) || !(b %in% names(est)))
      return(tibble(par = paste(a, "vs", b), dif = NA, p_raw = NA_real_))
    dif <- est[a] - est[b]
    se  <- sqrt(V[a,a] + V[b,b] - 2 * V[a,b])
    z   <- dif / se
    tibble(par = paste(a, "vs", b),
           dif = as.numeric(dif),
           OR_ratio = exp(as.numeric(dif)),     # cociente de OR (MH/ MUH) por DE
           p_raw = 2 * pnorm(-abs(z)))
  }
  pairs_df <- bind_rows(lapply(pares_bmi, function(p) contraste(p[1], p[2]))) %>%
    mutate(indice = idx_label, outcome = out_var, tipo = "BMI-matched")

  # -- Curvas de probabilidad predicha (6 fenotipos) ----------------------------
  edad_m <- mean(d$Edad)
  sexo_r <- levels(d$Sexo)[1]
  z_grid <- seq(quantile(d$z_idx, 0.05), quantile(d$z_idx, 0.95), length.out = 80)
  grilla <- expand.grid(z_idx = z_grid, pheno = levels(d$pheno),
                        Edad = edad_m, KEEP.OUT.ATTRS = FALSE,
                        stringsAsFactors = FALSE)
  grilla$pheno <- factor(grilla$pheno, levels = levels(d$pheno))
  grilla$Sexo  <- factor(sexo_r, levels = levels(d$Sexo))
  pr <- predict(m_full, newdata = grilla, type = "link", se.fit = TRUE)
  curvas <- grilla %>%
    mutate(
      idx_raw = z_idx * sdv + mu,
      prob    = plogis(pr$fit),
      lo      = plogis(pr$fit - 1.96 * pr$se.fit),
      hi      = plogis(pr$fit + 1.96 * pr$se.fit),
      indice  = idx_label, outcome = out_var
    )

  list(curvas = curvas, slopes = slopes, pairs = pairs_df, p_int = p_int)
}

# Contraste MH-overall vs MUH-overall (modelo 2 niveles): p = termino interaccion
analizar_overall <- function(df, idx_var, idx_label, out_var, mh_var) {
  usar_edad <- !idx_var %in% indices_edad_embebida
  d <- df %>%
    transmute(out = .data[[out_var]], idx = .data[[idx_var]],
              mh = .data[[mh_var]], Edad, Sexo) %>%
    filter(is.finite(idx), !is.na(out), !is.na(mh), !is.na(Edad), !is.na(Sexo))
  d$mh <- factor(d$mh, levels = c("MH","MUH"))
  if (n_distinct(d$mh) < 2) return(NULL)
  sdv <- sd(d$idx); if (!is.finite(sdv) || sdv == 0) return(NULL)
  d$z_idx <- (d$idx - mean(d$idx)) / sdv
  rhs_cov <- if (usar_edad) "Edad + Sexo" else "Sexo"
  m <- tryCatch(glm(as.formula(paste("out ~ z_idx * mh +", rhs_cov)),
                    data = d, family = binomial()), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  emt <- tryCatch(emmeans::emtrends(m, ~ mh, var = "z_idx"), error = function(e) NULL)
  if (is.null(emt)) return(NULL)
  es <- as.data.frame(summary(emt, infer = TRUE))
  tcol <- grep("\\.trend$", names(es), value = TRUE)[1]
  V <- as.matrix(vcov(emt)); est <- es[[tcol]]
  dif <- est[1] - est[2]
  se  <- sqrt(V[1,1] + V[2,2] - 2 * V[1,2])
  tibble(indice = idx_label, outcome = out_var, par = "MH-overall vs MUH-overall",
         dif = as.numeric(dif), OR_ratio = exp(as.numeric(dif)),
         p_raw = 2 * pnorm(-abs(dif / se)), tipo = "overall")
}

############################################################
# 5. CONFIG DE LA FIGURA 5 (seleccion de paneles)
# ----------------------------------------------------------
# OPCION 1: solo FLD, indices FMI/WHtR/BRI, en AMBAS definiciones (6 paneles).
#           Paneles elegidos por Holm p_adj (o fijados manualmente en FLD_FIJOS).
# OPCION 2: FLD (robusto por Holm) + CVD (ILUSTRATIVO: "curvas paralelas, sin
#           modificacion"; NO seleccionado por Holm). Se declara en el pie.
#
# Regla de layout: filas = combinaciones (outcome, indice); columnas = definiciones.
#   OPCION 1 (Empirically derived + Conventional): 3 filas x 2 col = 6 paneles.
#   OPCION 2 (Empirically derived + Conventional): 6 filas x 2 col = 12 paneles.
#   Poner DEFINICIONES <- "empirically_derived" reduce a la mitad las columnas.
############################################################

OPCION        <- 1                       # 1 o 2
UMBRAL_HOLM   <- 0.05                     # p_adj (Holm) para considerar "robusto"
FLD_FIJOS     <- c("FMI","ICE","BRI")     # var de indices FLD a fijar; NULL = elegir por Holm
N_CVD_ILUSTRA <- 3                        # no de indices CVD ilustrativos (solo OPCION 2), por AUC
DEFINICIONES  <- c("empirically_derived","conventional")       # definiciones a mostrar (columnas)

defs_tab <- tibble::tribble(
  ~key,     ~pheno_var,       ~mh_var,     ~label,
  "empirically_derived", "pheno6_empirically_derived", "empirically_derived_mh", "Definition B",
  "conventional",        "pheno6_conventional",        "conventional_mh",        "Definition A"
) %>% dplyr::filter(key %in% DEFINICIONES) %>% arrange(match(key, DEFINICIONES))

############################################################
# 6. TABLA HOLM (todos los indices) -> guia la seleccion de paneles
############################################################
idx_tabla <- indices_def %>% dplyr::filter(!var %in% indices_excluir)

analizar_definicion_tabla <- function(pheno_var, mh_var, sufijo) {
  cat("\n==== Tabla Holm |", sufijo, "|", nrow(idx_tabla), "indices x",
      nrow(outcomes_def), "outcomes (puede tardar) ====\n")
  filas <- list()
  for (oi in seq_len(nrow(outcomes_def))) {
    ov <- outcomes_def$var[oi]
    for (ii in seq_len(nrow(idx_tabla))) {
      iv <- idx_tabla$var[ii]; ilb <- idx_tabla$label[ii]
      par <- tryCatch(analizar_par(datos, iv, ilb, ov, pheno_var), error = function(e) NULL)
      ovl <- tryCatch(analizar_overall(datos, iv, ilb, ov, mh_var),  error = function(e) NULL)
      filas[[length(filas) + 1L]] <- tibble(
        outcome = ov, outcome_lab = outcomes_def$label[oi], var = iv, indice = ilb,
        p_int = if (is.null(par)) NA_real_ else par$p_int,
        ROR   = if (is.null(ovl)) NA_real_ else ovl$OR_ratio,
        p_raw = if (is.null(ovl)) NA_real_ else ovl$p_raw,
        inestable = if (is.null(par)) TRUE else any(par$slopes$inestable)
      )
    }
  }
  bind_rows(filas) %>% mutate(p_adj = p.adjust(p_raw, method = "holm"))
}

tab_empirically_derived <- analizar_definicion_tabla("pheno6_empirically_derived", "empirically_derived_mh", "Empirically derived")
tab_conventional   <- analizar_definicion_tabla("pheno6_conventional",   "conventional_mh",   "Conventional")

# Lookup de p_adj por (definicion, outcome, var)
padj_lu <- bind_rows(
  tab_empirically_derived %>% transmute(key = "empirically_derived", outcome, var, p_adj),
  tab_conventional   %>% transmute(key = "conventional",   outcome, var, p_adj)
)
get_padj <- function(k, ov, v) {
  x <- padj_lu$p_adj[padj_lu$key == k & padj_lu$outcome == ov & padj_lu$var == v]
  if (length(x) == 0) NA_real_ else x[1]
}

############################################################
# 7. SELECCION DE PANELES SEGUN OPCION
############################################################
lab_de <- function(v) indices_def$label[indices_def$var == v]

# --- FLD: indices fijados, o robustos por Holm en AMBAS definiciones ---
if (!is.null(FLD_FIJOS)) {
  fld_vars <- FLD_FIJOS
} else {
  robustos_por_def <- lapply(c("empirically_derived","conventional"), function(k) {
    tb <- if (k == "empirically_derived") tab_empirically_derived else tab_conventional
    tb %>% filter(outcome == "FLD", !is.na(p_adj), p_adj < UMBRAL_HOLM) %>% pull(var)
  })
  fld_vars <- Reduce(intersect, robustos_por_def)          # robustos en ambas definiciones
  if (length(fld_vars) > 0) {                              # ordenar por p_adj promedio, top-3
    ordv <- vapply(fld_vars, function(v)
      mean(c(get_padj("empirically_derived","FLD",v), get_padj("conventional","FLD",v)), na.rm = TRUE), numeric(1))
    fld_vars <- names(sort(ordv))[seq_len(min(3, length(fld_vars)))]
  }
}
fld_vars <- fld_vars[fld_vars %in% indices_def$var]

filas_sel <- tibble(out_var = "FLD", idx_var = fld_vars) %>%
  mutate(out_lab = "Fatty liver disease (FLD)",
         idx_label = vapply(idx_var, lab_de, character(1)), rol = "robusto")

# --- OPCION 2: agrega CVD ilustrativo (top-N por AUC; NO por Holm) ---
if (OPCION == 2) {
  cvd_vars <- top3 %>% filter(outcome == "CVD") %>% arrange(rank) %>%
    slice_head(n = N_CVD_ILUSTRA) %>% pull(var)
  filas_sel <- bind_rows(
    filas_sel,
    tibble(out_var = "CVD", idx_var = cvd_vars) %>%
      mutate(out_lab = "Cardiovascular disease (CVD)",
             idx_label = vapply(idx_var, lab_de, character(1)), rol = "ilustrativo")
  )
}

cat("\n>>> OPCION", OPCION, "| definiciones:", paste(defs_tab$key, collapse = ", "),
    "| paneles totales:", nrow(filas_sel) * nrow(defs_tab), "<<<\n")
print(as.data.frame(filas_sel %>% select(out_var, idx_var, idx_label, rol)), row.names = FALSE)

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

############################################################
# 8. CONSTRUCCION DE PANELES Y FIGURA
############################################################
# Abreviaturas de etiquetas de indice SOLO para la figura (no afecta tablas)
abrev_idx_map <- c("Fat mass index (FMI)" = "FMI, kg/m\u00b2")
abrev_idx <- function(lab) {
  if (!is.null(lab) && lab %in% names(abrev_idx_map)) unname(abrev_idx_map[lab]) else lab
}

hacer_panel <- function(idx_var, idx_label, out_var, def_row, rol) {
  r <- analizar_par(datos, idx_var, idx_label, out_var, def_row$pheno_var)
  if (is.null(r)) return(
    ggplot() + theme_void() +
      annotate("text", x = 0, y = 0, size = 3,
               label = paste0(idx_label, "\n(", out_var, " / ", def_row$label,
                              ")\nsin datos suficientes")))
  padj <- get_padj(def_row$key, out_var, idx_var)
  etiquetas <- r$curvas %>% group_by(pheno) %>% slice_max(idx_raw, n = 1) %>% ungroup()
  # Texto en plotmath para P en italica, p. ej. "P for interaction <0.001; Holm-adjusted P = 0.002"
  p_val <- function(v) { s <- fmt_p(v); if (substr(s, 1, 1) %in% c("<", ">")) s else paste("=", s) }
  p_txt <- if (is.na(r$p_int)) "italic(P)~'for interaction NA'" else
    paste0("italic(P)~'for interaction ", p_val(r$p_int), "'")
  holm_txt <- if (!is.na(padj)) paste0("*'; Holm-adjusted '*italic(P)~'", p_val(padj), "'") else ""
  rol_txt <- if (rol == "ilustrativo") "*'; illustrative'" else ""

  ggplot(r$curvas, aes(idx_raw, prob, color = pheno, fill = pheno)) +
    {if (mostrar_ic) geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.07, color = NA)} +
    geom_line(linewidth = 0.9) +
    ggrepel::geom_text_repel(
      data = etiquetas, aes(label = pheno), size = 2.3, fontface = "bold",
      hjust = 0, direction = "y", nudge_x = diff(range(r$curvas$idx_raw)) * 0.04,
      segment.size = 0.2, segment.alpha = 0.4, box.padding = 0.1,
      min.segment.length = 0, show.legend = FALSE) +
    # p de interaccion en la esquina INFERIOR DERECHA del panel
    annotate("text", x = Inf, y = -Inf, label = paste0(p_txt, holm_txt, rol_txt), parse = TRUE,
             hjust = 1.05, vjust = -2.0, size = 2.4, color = "gray30",
             inherit.aes = FALSE) +
    scale_color_manual(values = colores_6) + scale_fill_manual(values = colores_6) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.18))) +
    scale_y_continuous(labels = function(x) round(x * 100)) +
    labs(title = NULL, subtitle = NULL,
         x = abrev_idx(idx_label), y = "Predicted probability (%)") +
    theme_minimal(base_size = 9) +
    theme(legend.position = "none", panel.grid.minor = element_blank())
}

# Rellenar por fila: cada (outcome,indice) -> una columna por definicion
paneles <- list(); k <- 0
for (i in seq_len(nrow(filas_sel))) {
  for (j in seq_len(nrow(defs_tab))) {
    k <- k + 1
    paneles[[k]] <- hacer_panel(filas_sel$idx_var[i], filas_sel$idx_label[i],
                                filas_sel$out_var[i], defs_tab[j, ], filas_sel$rol[i])
  }
}

cap <- if (OPCION == 2) {
  paste0("Phenotypes: MH/MUH x NW/OW/OB (labelled on curves). FLD panels were selected by ",
         "Holm-adjusted index x phenotype interaction; CVD panels are illustrative (parallel ",
         "gradients, not Holm-selected). Curves adjusted for age and sex.")
} else {
  paste0("Phenotypes: MH/MUH x NW/OW/OB (labelled on curves). Panels selected by Holm-adjusted ",
         "index x phenotype interaction (robust under both definitions). Adjusted for age and sex.")
}

# --- Orden de columnas INVERTIDO solo para la figura -------------------------
# (la columna que estaba a la derecha pasa a la izquierda y viceversa)
n_def   <- nrow(defs_tab)
n_fil   <- nrow(filas_sel)
orden_p <- unlist(lapply(seq_len(n_fil), function(i) (i - 1) * n_def + rev(seq_len(n_def))))
paneles_fig <- paneles[orden_p]

# --- Letras de panel A-F (EJPC) y encabezado de columna ------------------------
for (k in seq_along(paneles_fig)) {
  paneles_fig[[k]] <- paneles_fig[[k]] + labs(tag = LETTERS[k]) +
    theme(plot.tag = element_text(face = "bold", size = 12),
          plot.tag.position = "topleft")
}
etiqueta_def <- c(conventional = "Definition A", empirically_derived = "Definition B")
caja_titulo <- function(txt) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = txt, fontface = "bold", size = 4) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void()
}
cajas <- lapply(unname(etiqueta_def[rev(defs_tab$key)]), caja_titulo)

fig5 <- patchwork::wrap_plots(c(cajas, paneles_fig),
                              nrow = n_fil + 1, ncol = n_def, byrow = TRUE,
                              heights = c(0.10, rep(1, n_fil)))
print(fig5)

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

guardar_figura(fig5, "Figure_5", ancho = 10.5, alto = 9.2)

############################################################
# 9. TABLA ACOMPANANTE (solo paneles mostrados)
#    OR/DE por fenotipo + p-int + Holm p_adj + ROR (MH-overall vs MUH-overall)
############################################################
filas_tab <- list()
for (i in seq_len(nrow(filas_sel))) {
  for (j in seq_len(nrow(defs_tab))) {
    dr <- defs_tab[j, ]
    r  <- tryCatch(analizar_par(datos, filas_sel$idx_var[i], filas_sel$idx_label[i],
                                filas_sel$out_var[i], dr$pheno_var), error = function(e) NULL)
    ov <- tryCatch(analizar_overall(datos, filas_sel$idx_var[i], filas_sel$idx_label[i],
                                    filas_sel$out_var[i], dr$mh_var), error = function(e) NULL)
    if (is.null(r)) next
    sl <- r$slopes %>%
      transmute(pheno, val = sprintf("%.2f (%.2f-%.2f)", OR, OR_low, OR_high)) %>%
      tidyr::pivot_wider(names_from = pheno, values_from = val)
    pa <- get_padj(dr$key, filas_sel$out_var[i], filas_sel$idx_var[i])
    filas_tab[[length(filas_tab) + 1L]] <- bind_cols(
      tibble(
        Definition = dr$label, Outcome = filas_sel$out_lab[i], Index = filas_sel$idx_label[i],
        Role = filas_sel$rol[i],
        `P interaction` = fmt_p(r$p_int),
        `Holm-adjusted P` = fmt_p(pa),
        ROR = if (is.null(ov)) NA_real_ else round(ov$OR_ratio, 2)
      ),
      sl)
  }
}
tabla_figura5 <- bind_rows(filas_tab)
cat("\n===== TABLA ACOMPANANTE FIGURA 5 (paneles mostrados) =====\n")
cat("OR/DE = OR del indice por 1 DE dentro de cada fenotipo. ROR = cociente MH/MUH overall.\n")
print(as.data.frame(tabla_figura5), row.names = FALSE)

############################################################
# 10. TABLA HOLM COMPLETA (26 indices x 3 outcomes) -> SUPPLEMENTARY TABLE S4
############################################################
fmt_pv  <- function(p) ifelse(is.na(p), "NA", fmt_p(p))
fmt_ror <- function(x) ifelse(is.na(x), "NA", sprintf("%.2f", x))
mark    <- function(p) ifelse(!is.na(p) & p < 0.05, "*", "")

z <- tab_empirically_derived %>% transmute(outcome, outcome_lab, var, indice,
                                           `Definition B P interaction` = fmt_pv(p_int), `Definition B ROR` = fmt_ror(ROR),
                                           `Definition B Holm-adjusted P` = paste0(fmt_pv(p_adj), mark(p_adj)), z_inest = inestable)
m <- tab_conventional %>% transmute(outcome, var,
                                    `Definition A P interaction` = fmt_pv(p_int), `Definition A ROR` = fmt_ror(ROR),
                                    `Definition A Holm-adjusted P` = paste0(fmt_pv(p_adj), mark(p_adj)), m_inest = inestable)

tabla_holm_todos <- z %>% left_join(m, by = c("outcome","var")) %>%
  arrange(match(outcome, outcomes_def$var), indice) %>%
  mutate(Unstable = if_else(z_inest | m_inest, "yes", "")) %>%
  select(Outcome = outcome_lab, Index = indice,
         `Definition A P interaction`, `Definition A ROR`, `Definition A Holm-adjusted P`,
         `Definition B P interaction`, `Definition B ROR`, `Definition B Holm-adjusted P`, Unstable)

cat("\n================= TABLA HOLM (todos los indices) =================\n")
cat("* = p_adj < 0.05 (Holm dentro de la definicion, familia =",
    nrow(idx_tabla) * nrow(outcomes_def), "tests).\n\n")
print(as.data.frame(tabla_holm_todos), row.names = FALSE)

cat("\nListo. OPCION", OPCION,
    "- Figura 5 + tabla acompanante + tabla Holm completa (mostradas en R, sin guardar).\n")