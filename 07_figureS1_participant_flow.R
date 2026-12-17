############################################################
# FLUJO DE PARTICIPANTES Y CRITERIOS DE CLASIFICACION
# Manuscrito MH - European Journal of Preventive Cardiology
#
# Objetivo: documentar para Methods / diagrama de flujo (apendice):
#   1. N total del corte y exclusiones secuenciales por motivo -> N final
#   2. Exclusiones no secuenciales (cuantos fallan cada criterio)
#   3. Manejo del ayuno >=8 h en el componente de glucosa (Definicion A)
#   4. Componentes clasificados como "normales" sin dato de laboratorio
#   5. Bajo peso (IMC <18.5) y edad
#   6. Datos faltantes en outcomes dentro de la poblacion final
#
# Preparacion de variables y poblacion analitica identicas a
# 01_table1_characteristics.R. Solo imprime en consola.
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

safe_bool <- function(x) {
  y <- normalizar_texto(x)
  case_when(
    y %in% c("TRUE", "VERDADERO", "SI", "1", "YES") ~ 1L,
    y %in% c("FALSE", "FALSO", "NO", "0")           ~ 0L,
    TRUE                                            ~ NA_integer_
  )
}

clip_rango <- function(x, lo, hi) if_else(!is.na(x) & x >= lo & x <= hi, x, NA_real_)

fmt_n <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

linea <- function(texto, n, den = NULL) {
  pct <- if (!is.null(den) && den > 0) sprintf(" (%.1f%%)", 100 * n / den) else ""
  cat(sprintf("  %-66s %10s%s\n", texto, fmt_n(n), pct))
}

titulo <- function(txt) {
  cat("\n", strrep("=", 90), "\n", txt, "\n", strrep("=", 90), "\n", sep = "")
}

# == Preparacion de variables (identica a Tabla 1) =============================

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

    IMC_RAW = suppressWarnings(as.numeric(ANTROPOMETRIA.IMC)),
    IMC     = IMC_RAW,
    CINTURA_RAW = suppressWarnings(as.numeric(ANTROPOMETRIA.CIRCUNFERENCIA_CINTURA)),
    CINTURA     = CINTURA_RAW,
    ICC_RAW = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    ICC     = ICC_RAW,

    AYUNO_HORAS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSA_RAW = suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)),
    TG          = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    HDL         = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    TAS         = suppressWarnings(as.numeric(METABOLICOS.SISTOLICA)),
    TAD         = suppressWarnings(as.numeric(METABOLICOS.DIASTOLICA)),

    diabetes           = safe_bool(HISTORIA_MEDICA.DIABETES),
    diabetes_tipo1     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO1),
    diabetes_tipo2     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO2),
    pastillas_glucosa  = safe_bool(HISTORIA_MEDICA.PASTILL_CONTROL_AZUCAR),
    insulina_glucosa   = safe_bool(HISTORIA_MEDICA.INSULINA_CONTROL_AZUCAR),
    tratamiento_azucar = safe_bool(HISTORIA_MEDICA.TRATAMIENTO_AZUCAR),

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
  mutate(
    IMC         = clip_rango(IMC,         12,   70),
    CINTURA     = clip_rango(CINTURA,     50,  200),
    ICC         = clip_rango(ICC,        0.6,  1.5),
    GLUCOSA_RAW = clip_rango(GLUCOSA_RAW, 40,  600),
    TG          = clip_rango(TG,          20, 2000),
    HDL         = clip_rango(HDL,         10,  150),
    TAS         = clip_rango(TAS,         70,  260),
    TAD         = clip_rango(TAD,         40,  160),
    EDAD_REGISTRO   = clip_rango(EDAD_REGISTRO_RAW, 18, 110),
    ANIO_NACIMIENTO = clip_rango(ANIO_NACIMIENTO, 1900, ANIO_REFERENCIA),
    EDAD_NACIMIENTO = clip_rango(ANIO_REFERENCIA - ANIO_NACIMIENTO, 18, 110),
    EDAD_INBODY     = clip_rango(EDAD_INBODY_RAW, 18, 110),
    Edad = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
  ) %>%
  mutate(
    GLUCOSA = if_else(AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),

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
    glucosa_autorreporte_pos = (diabetes == 1L | diabetes_tipo1 == 1L |
      diabetes_tipo2 == 1L | pastillas_glucosa == 1L |
      insulina_glucosa == 1L | tratamiento_azucar == 1L) %in% TRUE,
    mets_glucosa = case_when(
      (!is.na(GLUCOSA) & GLUCOSA >= 100) | glucosa_autorreporte_pos ~ 1L,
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
    ),

    ESTADO_PESO = case_when(
      !is.na(IMC) & IMC < 18.5              ~ "Underweight",
      !is.na(IMC) & IMC >= 18.5 & IMC < 25  ~ "Normal weight",
      !is.na(IMC) & IMC >= 25   & IMC < 30  ~ "Overweight",
      !is.na(IMC) & IMC >= 30               ~ "Obesity",
      TRUE ~ NA_character_
    )
  )

N0 <- nrow(datos_sin_filtro)

# == 1. FLUJO SECUENCIAL DE EXCLUSIONES ========================================

titulo("1. FLUJO SECUENCIAL DE EXCLUSIONES (orden de los filtros de Tabla 1 / Figura 1)")

paso0 <- datos_sin_filtro
paso1 <- paso0 %>% filter(!is.na(IMC))
paso2 <- paso1 %>% filter(IMC >= 18.5)
paso3 <- paso2 %>% filter(!is.na(Sexo_bin))
paso4 <- paso3 %>% filter(!is.na(MetS_label))
paso5 <- paso4 %>% filter(!is.na(Zembic_label))

excl1 <- paso0 %>% filter(is.na(IMC))

linea("Participantes en el corte (filas en la base)", N0)
cat("\n")
linea("Excluidos: IMC faltante o fuera de rango (12-70 kg/m2)", nrow(paso0) - nrow(paso1), N0)
linea("    - IMC faltante en la base", sum(is.na(excl1$IMC_RAW)), N0)
linea("    - IMC fuera de rango fisiologico", sum(!is.na(excl1$IMC_RAW)), N0)
linea("Excluidos: bajo peso (IMC <18.5 kg/m2)", nrow(paso1) - nrow(paso2), N0)
linea("Excluidos: sexo faltante o no interpretable", nrow(paso2) - nrow(paso3), N0)
linea("Excluidos: Definicion A no clasificable (>=1 componente faltante)", nrow(paso3) - nrow(paso4), N0)
linea("Excluidos: Definicion B no clasificable (>=1 componente faltante)", nrow(paso4) - nrow(paso5), N0)
cat("\n")
linea("POBLACION ANALITICA FINAL", nrow(paso5), N0)

cat("\n  Valores crudos de sexo entre los excluidos por sexo:\n")
print(paso2 %>% filter(is.na(Sexo_bin)) %>% count(SEXO_RAW, sort = TRUE), n = Inf)

# Componentes faltantes entre excluidos por Definicion A
excl_A <- paso3 %>% filter(is.na(MetS_label))
cat("\n  Componente faltante entre excluidos por Definicion A (no excluyentes, N =",
    fmt_n(nrow(excl_A)), "):\n")
linea("    - Cintura", sum(is.na(excl_A$mets_cintura)), nrow(excl_A))
linea("    - Trigliceridos (sin TG y sin dato de tratamiento)", sum(is.na(excl_A$mets_tg)), nrow(excl_A))
linea("    - HDL (sin HDL y sin dato de tratamiento)", sum(is.na(excl_A$mets_hdl)), nrow(excl_A))
linea("    - Presion (sin TAS/TAD y sin dato de tratamiento)", sum(is.na(excl_A$mets_presion)), nrow(excl_A))
linea("    - Glucosa (sin glucosa en ayuno y sin autorreporte)", sum(is.na(excl_A$mets_glucosa)), nrow(excl_A))
linea("    - Dos o mas componentes faltantes", sum(excl_A$mets_componentes_validos <= 3L), nrow(excl_A))

excl_B <- paso4 %>% filter(is.na(Zembic_label))
cat("\n  Componente faltante entre excluidos por Definicion B (no excluyentes, N =",
    fmt_n(nrow(excl_B)), "):\n")
linea("    - Diabetes (pregunta general sin respuesta)", sum(is.na(excl_B$zembic_diabetes)), nrow(excl_B))
linea("    - Presion (sin TAS y sin dato de tratamiento)", sum(is.na(excl_B$zembic_presion)), nrow(excl_B))
linea("    - Indice cintura-cadera", sum(is.na(excl_B$zembic_icc)), nrow(excl_B))
linea("        - ICC faltante en la base", sum(is.na(excl_B$ICC_RAW)), nrow(excl_B))
linea("        - ICC fuera de rango (0.6-1.5)", sum(!is.na(excl_B$ICC_RAW) & is.na(excl_B$ICC)), nrow(excl_B))

# == 2. EXCLUSIONES NO SECUENCIALES ============================================

titulo("2. CRITERIOS DE EXCLUSION EVALUADOS DE FORMA INDEPENDIENTE (sobre el total del corte)")

ind <- datos_sin_filtro %>%
  mutate(
    f_imc     = is.na(IMC),
    f_bajo    = !is.na(IMC) & IMC < 18.5,
    f_sexo    = is.na(Sexo_bin),
    f_defA    = is.na(MetS_label),
    f_defB    = is.na(Zembic_label),
    n_motivos = f_imc + f_bajo + f_sexo + f_defA + f_defB
  )

linea("IMC faltante o fuera de rango", sum(ind$f_imc), N0)
linea("Bajo peso", sum(ind$f_bajo), N0)
linea("Sexo faltante", sum(ind$f_sexo), N0)
linea("Definicion A no clasificable", sum(ind$f_defA), N0)
linea("Definicion B no clasificable", sum(ind$f_defB), N0)
linea("Excluidos por un solo motivo", sum(ind$n_motivos == 1L), N0)
linea("Excluidos por dos o mas motivos", sum(ind$n_motivos >= 2L), N0)
linea("Bajo peso como UNICO motivo de exclusion", sum(ind$f_bajo & ind$n_motivos == 1L), N0)

# == Poblacion final ===========================================================

datos <- paso5
N_final <- nrow(datos)

# == 3. MANEJO DEL AYUNO Y COMPONENTE DE GLUCOSA (DEFINICION A) ================

titulo("3. AYUNO Y COMPONENTE DE GLUCOSA - DEFINICION A (poblacion final)")

datos <- datos %>%
  mutate(
    ayuno_cat = case_when(
      is.na(AYUNO_HORAS)                         ~ "Horas de ayuno faltantes",
      AYUNO_HORAS < 8                            ~ "Ayuno <8 h",
      AYUNO_HORAS >= 8 & !is.na(GLUCOSA)         ~ "Ayuno >=8 h con glucosa valida",
      AYUNO_HORAS >= 8 & is.na(GLUCOSA)          ~ "Ayuno >=8 h sin glucosa valida",
      TRUE ~ "Otro"
    ),
    fuente_glucosa = case_when(
      mets_glucosa == 1L & glucosa_autorreporte_pos             ~ "Positivo por autorreporte (dx o tratamiento)",
      mets_glucosa == 1L & !glucosa_autorreporte_pos            ~ "Positivo solo por glucosa en ayuno >=100",
      mets_glucosa == 0L & !is.na(GLUCOSA)                      ~ "Negativo con glucosa en ayuno medida",
      mets_glucosa == 0L & is.na(GLUCOSA)                       ~ "Negativo SIN glucosa (solo autorreporte negativo)",
      TRUE ~ "Otro"
    )
  )

cat("\n  Estado de ayuno:\n")
tab_ayuno <- datos %>% count(ayuno_cat)
for (i in seq_len(nrow(tab_ayuno))) linea(paste0("    - ", tab_ayuno$ayuno_cat[i]), tab_ayuno$n[i], N_final)

cat("\n  Origen de la clasificacion del componente de glucosa:\n")
tab_fuente <- datos %>% count(fuente_glucosa)
for (i in seq_len(nrow(tab_fuente))) linea(paste0("    - ", tab_fuente$fuente_glucosa[i]), tab_fuente$n[i], N_final)

cat("\n  Glucosa negativa SIN medicion, por clasificacion final de Definicion A:\n")
sin_lab <- datos %>% filter(fuente_glucosa == "Negativo SIN glucosa (solo autorreporte negativo)")
tab_sin_lab <- sin_lab %>% count(MetS_label)
for (i in seq_len(nrow(tab_sin_lab))) linea(paste0("    - ", tab_sin_lab$MetS_label[i]), tab_sin_lab$n[i], nrow(sin_lab))

vulnerables <- datos %>%
  filter(MetS_label == "MH", mets_n == 1L,
         fuente_glucosa == "Negativo SIN glucosa (solo autorreporte negativo)")
cat("\n  Participantes MH (Def. A) con 1 componente presente y glucosa no medida:\n")
cat("  (pasarian a MUH si su glucosa en ayuno hubiera sido >=100 mg/dL)\n")
linea("    - n", nrow(vulnerables), sum(datos$MetS_label == "MH"))
cat("    (porcentaje sobre el total de MH por Definicion A)\n")

# == 4. COMPONENTES "NORMALES" SIN DATO DE LABORATORIO/MEDICION ================

titulo("4. COMPONENTES CLASIFICADOS COMO NEGATIVOS SIN MEDICION (poblacion final)")
cat("  Regla de los scripts: un componente solo es NA si TODAS sus fuentes faltan;\n")
cat("  si falta la medicion pero la pregunta de tratamiento es 'No', queda en 0.\n\n")

linea("Def. A - TG negativo sin TG medido", sum(datos$mets_tg == 0L & is.na(datos$TG)), N_final)
linea("Def. A - HDL negativo sin HDL medido", sum(datos$mets_hdl == 0L & is.na(datos$HDL)), N_final)
linea("Def. A - Presion negativa sin TAS ni TAD", sum(datos$mets_presion == 0L & is.na(datos$TAS) & is.na(datos$TAD)), N_final)
linea("Def. A - Glucosa negativa sin glucosa en ayuno", sum(datos$mets_glucosa == 0L & is.na(datos$GLUCOSA)), N_final)
linea("Def. B - Presion negativa sin TAS", sum(datos$zembic_presion == 0L & is.na(datos$TAS)), N_final)
linea("Def. A - Al menos un componente negativo sin medicion",
      sum((datos$mets_tg == 0L & is.na(datos$TG)) |
            (datos$mets_hdl == 0L & is.na(datos$HDL)) |
            (datos$mets_presion == 0L & is.na(datos$TAS) & is.na(datos$TAD)) |
            (datos$mets_glucosa == 0L & is.na(datos$GLUCOSA))), N_final)

cat("\n  Consistencia del criterio de diabetes entre definiciones:\n")
cat("  (Def. B usa solo la pregunta general de diabetes; Def. A usa tambien tipo 1/2 y tratamiento)\n")
linea("    - Diabetes general = No, pero tipo 1/2 o tratamiento = Si",
      sum(datos$diabetes == 0L & datos$glucosa_autorreporte_pos, na.rm = TRUE), N_final)

# == 5. BAJO PESO Y EDAD =======================================================

titulo("5. CATEGORIAS DE IMC Y EDAD")

cat("\n  Categorias de IMC en el corte completo (IMC valido):\n")
tab_imc0 <- datos_sin_filtro %>% filter(!is.na(ESTADO_PESO)) %>% count(ESTADO_PESO)
for (i in seq_len(nrow(tab_imc0))) linea(paste0("    - ", tab_imc0$ESTADO_PESO[i]), tab_imc0$n[i], sum(tab_imc0$n))

cat("\n  Categorias de IMC en la poblacion final:\n")
tab_imc1 <- datos %>% count(ESTADO_PESO)
for (i in seq_len(nrow(tab_imc1))) linea(paste0("    - ", tab_imc1$ESTADO_PESO[i]), tab_imc1$n[i], N_final)

cat("\n  Edad:\n")
linea("    - Edad de registro cruda <18 anios (corte completo)",
      sum(datos_sin_filtro$EDAD_REGISTRO_RAW < 18, na.rm = TRUE), N0)
linea("    - Edad faltante en la poblacion final (no excluidos)", sum(is.na(datos$Edad)), N_final)
linea("    - Edad tomada de registro", sum(!is.na(datos$EDAD_REGISTRO)), N_final)
linea("    - Edad tomada de anio de nacimiento", sum(is.na(datos$EDAD_REGISTRO) & !is.na(datos$EDAD_NACIMIENTO)), N_final)
linea("    - Edad tomada de InBody",
      sum(is.na(datos$EDAD_REGISTRO) & is.na(datos$EDAD_NACIMIENTO) & !is.na(datos$EDAD_INBODY)), N_final)

# == 6. OUTCOMES FALTANTES EN LA POBLACION FINAL ===============================

titulo("6. DATOS FALTANTES EN OUTCOMES (poblacion final; no se excluyeron)")

linea("CVD faltante", sum(is.na(datos$CVD)), N_final)
linea("FLD faltante", sum(is.na(datos$higado_bin)), N_final)
linea("CKD faltante", sum(is.na(datos$ENF_RENAL)), N_final)
linea("Al menos un outcome faltante",
      sum(is.na(datos$CVD) | is.na(datos$higado_bin) | is.na(datos$ENF_RENAL)), N_final)

n_completos <- sum(!is.na(datos$CVD) & !is.na(datos$higado_bin) & !is.na(datos$ENF_RENAL))
linea("Con los tres outcomes completos", n_completos, N_final)
linea("Con edad, sexo y los tres outcomes completos (modelos ajustados)",
      sum(!is.na(datos$Edad) & !is.na(datos$CVD) & !is.na(datos$higado_bin) &
            !is.na(datos$ENF_RENAL)), N_final)

cat("\n  Referencia: el manuscrito reporta N = 94,713 (Results) y N = 92,746 (Summary).\n")

# == 7. RESUMEN PARA EL DIAGRAMA DE FLUJO ======================================

titulo("7. RESUMEN PARA EL DIAGRAMA DE FLUJO")

flujo <- tibble(
  Paso = c(
    "Participantes en el corte",
    "Excluidos: IMC faltante o fuera de rango",
    "Excluidos: bajo peso (IMC <18.5)",
    "Excluidos: sexo faltante",
    "Excluidos: Definicion A no clasificable",
    "Excluidos: Definicion B no clasificable",
    "Poblacion analitica final",
    "   Normal weight",
    "   Overweight",
    "   Obesity"
  ),
  n = c(
    N0,
    nrow(paso0) - nrow(paso1),
    nrow(paso1) - nrow(paso2),
    nrow(paso2) - nrow(paso3),
    nrow(paso3) - nrow(paso4),
    nrow(paso4) - nrow(paso5),
    N_final,
    sum(datos$ESTADO_PESO == "Normal weight"),
    sum(datos$ESTADO_PESO == "Overweight"),
    sum(datos$ESTADO_PESO == "Obesity")
  )
) %>%
  mutate(n = fmt_n(n))

print(flujo, n = Inf, width = Inf)
