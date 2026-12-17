############################################################
# FIGURA 2 - CONTRIBUCION RELATIVA DE CADA CRITERIO (VERSION HORIZONTAL)
# Outcomes: CVD, FLD, CKD | Definiciones: A (Conventional) y B (Empirically derived)
#
# Produce UNA sola figura y UN solo archivo:
#   Figure_2_MH.pdf (vectorial, 19 x 8.1 pulgadas)
#     a) contribucion relativa de cada criterio (dominancia general,
#        McFadden R2, %), barras apiladas A / B por outcome
#     b) OR ajustados (IC 95%) de cada criterio, filas A / B por outcome
#   Paneles lado a lado (a izquierda, b derecha), leyenda abajo.
#
# Indicaciones de la revista aplicadas a la figura:
#   - sin titulo ni subtitulo dentro de la grafica
#   - paneles identificados con letra mayuscula: A y B (EJPC)
#   - sin marco (box outline) alrededor de los paneles
#   - nomenclatura igual al texto: A / B, CVD / FLD / CKD, OR (95% CI)
#   - texto agrandado para legibilidad al reducir la figura
#
# Las tablas (LR chi-square, dominancia, OR/AUC/DeLong, bloque de criterios)
# se imprimen en consola; no se guardan archivos de tablas.
#
# CRITERIOS Y POBLACION: IDENTICOS AL PIPELINE FINAL DE LA TABLA 2.
#   Edad = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
#   Ajuste por edad + sexo (AJUSTAR_IMC <- FALSE).
# En criterios compuestos:
#   1 = cualquiera de las opciones es positiva;
#   0 = ninguna es positiva y al menos una opcion es evaluable;
#   NA = todas las opciones estan ausentes/no interpretables.
# Se excluye IMC<18.5 y se exige clasificacion resoluble para ambas definiciones.
#
# Correr TODO de una vez (Ctrl+A, Ctrl+Enter / Source).
#
# R 4.5.3.
############################################################

# ======================== 0. PAQUETES ========================
pkgs <- c("dplyr","tidyr","readr","stringr","ggplot2","pROC","patchwork")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
invisible(lapply(pkgs, library, character.only = TRUE))

# ======================== 1. CONFIGURACION ========================
# Ruta al archivo de cuestionario de oriGen (solicitar acceso; ver README).
ruta_base       <- "path/to/CUESTIONARIO_oriGen-100k_v1.tsv"
ANIO_REFERENCIA <- 2025L       # para estimar edad desde el ano de nacimiento (== Tabla 2)
AJUSTAR_IMC     <- FALSE       # FALSE = ajustar por Edad + Sexo (sin IMC) ; TRUE = + IMC

base <- read_tsv(
  ruta_base,
  show_col_types = FALSE,
  locale = locale(encoding = "latin1")   # si ves acentos raros en el texto, usa "windows-1252"
)

# ======================== 2. FUNCIONES AUXILIARES ========================
normalizar_texto <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- iconv(x, from = "", to = "UTF-8", sub = "")
  x <- trimws(x); x <- str_to_upper(x)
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
clip_rango <- function(x, lo, hi) if_else(!is.na(x) & x >= lo & x <= hi, x, NA_real_)
roc_fija   <- function(y, p) pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)

# ======================== 3. PREPARACION DE DATOS (== Tabla 2) ========================
datos <- base %>%
  transmute(
    # --- Fuentes de edad (== Tabla 2) ---
    EDAD_REGISTRO_RAW = suppressWarnings(as.numeric(PARTICIPANTE.EDAD_REGISTRO)),
    ANIO_NACIMIENTO   = suppressWarnings(as.numeric(PARTICIPANTE.YYYY_NACIMIENTO)),
    EDAD_INBODY_RAW   = suppressWarnings(as.numeric(INBODY.Age)),

    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    Sexo = case_when(
      SEXO_RAW %in% c("H","HOMBRE","MASCULINO","MALE","MAN")       ~ "Male",
      SEXO_RAW %in% c("M","MUJER","F","FEMENINO","FEMALE","WOMAN") ~ "Female",
      TRUE ~ NA_character_
    ),
    IMC         = suppressWarnings(as.numeric(ANTROPOMETRIA.IMC)),
    CINTURA     = suppressWarnings(as.numeric(ANTROPOMETRIA.CIRCUNFERENCIA_CINTURA)),
    ICC         = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    AYUNO_HORAS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSA_RAW = suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)),
    TG          = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    HDL         = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    TAS         = suppressWarnings(as.numeric(METABOLICOS.SISTOLICA)),
    TAD         = suppressWarnings(as.numeric(METABOLICOS.DIASTOLICA)),
    # Diagnostico y tratamiento glucemico
    diabetes           = safe_bool(HISTORIA_MEDICA.DIABETES),
    diabetes_tipo1     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO1),
    diabetes_tipo2     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO2),
    pastillas_glucosa  = safe_bool(HISTORIA_MEDICA.PASTILL_CONTROL_AZUCAR),
    insulina_glucosa   = safe_bool(HISTORIA_MEDICA.INSULINA_CONTROL_AZUCAR),
    tratamiento_azucar = safe_bool(HISTORIA_MEDICA.TRATAMIENTO_AZUCAR),

    # Tratamientos usados en Conventional y Empirically derived
    medicamento_presion = safe_bool(HISTORIA_MEDICA.PASTILLAS_PRESION_ALTA),
    med_lipidos_bin      = safe_bool(HISTORIA_MEDICA.TRATA_MEDICAMENTO),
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
  # LIMPIEZA por rango fisiologico (== Tabla 2), incluidas las 3 fuentes de edad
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
    EDAD_INBODY     = clip_rango(EDAD_INBODY_RAW, 18, 110)
  ) %>%
  mutate(
    # --- EDAD COALESCIDA (== Tabla 2) ---
    Edad = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY),

    GLUCOSA = if_else(AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),
    Sexo    = factor(Sexo, levels = c("Female","Male")),

    # Outcomes compuestos con la misma logica de informacion parcial:
    # 1 si cualquiera es positiva; 0 si ninguna es positiva y al menos una
    # fuente es evaluable; NA solo si todas las fuentes estan ausentes.
    CVD = case_when(
      cvd_1 == 1L | cvd_2 == 1L | cvd_3 == 1L |
        cvd_4 == 1L | cvd_5 == 1L | cvd_6 == 1L ~ 1L,
      !is.na(cvd_1) | !is.na(cvd_2) | !is.na(cvd_3) |
        !is.na(cvd_4) | !is.na(cvd_5) | !is.na(cvd_6) ~ 0L,
      TRUE ~ NA_integer_
    ),

    FLD = case_when(
      higado_bin == 1L ~ 1L,
      higado_bin == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),

    CKD = case_when(
      renal_1 == 1L | renal_2 == 1L | renal_3 == 1L | renal_4 == 1L ~ 1L,
      !is.na(renal_1) | !is.na(renal_2) |
        !is.na(renal_3) | !is.na(renal_4) ~ 0L,
      TRUE ~ NA_integer_
    ),

    # -------------------------------------------------------------------------
    # DEFINICIONES DE SALUD METABOLICA
    # Pipeline final de la Tabla 2
    #
    # 1 = criterio alterado/presente
    # 0 = ninguna opcion positiva y al menos una opcion evaluable
    # NA = todas las opciones del criterio ausentes/no interpretables
    # -------------------------------------------------------------------------

    # Tratamiento hipoglucemiante
    tratamiento_glucosa = case_when(
      pastillas_glucosa == 1L |
        insulina_glucosa == 1L |
        tratamiento_azucar == 1L ~ 1L,

      !is.na(pastillas_glucosa) |
        !is.na(insulina_glucosa) |
        !is.na(tratamiento_azucar) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # ========================= EMPIRICALLY DERIVED =========================

    # 1) Diabetes mellitus autorreportada
    empirically_derived_diabetes = case_when(
      diabetes == 1L ~ 1L,
      diabetes == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),

    # 2) TAS >=130 mmHg o tratamiento antihipertensivo
    empirically_derived_presion = case_when(
      (!is.na(TAS) & TAS >= 130) |
        medicamento_presion == 1L ~ 1L,

      !is.na(TAS) |
        !is.na(medicamento_presion) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # 3) ICC >=0.95 en mujeres o >=1.03 en hombres
    empirically_derived_adiposidad = case_when(
      Sexo == "Female" & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      Sexo == "Female" & !is.na(ICC) & ICC < 0.95  ~ 0L,
      Sexo == "Male"   & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      Sexo == "Male"   & !is.na(ICC) & ICC < 1.03  ~ 0L,
      TRUE ~ NA_integer_
    ),

    empirically_derived_componentes_validos = rowSums(!is.na(cbind(
      empirically_derived_diabetes,
      empirically_derived_presion,
      empirically_derived_adiposidad
    ))),

    empirically_derived_n = if_else(
      empirically_derived_componentes_validos == 3L,
      empirically_derived_diabetes + empirically_derived_presion + empirically_derived_adiposidad,
      NA_integer_
    ),

    empirically_derived_bin = case_when(
      !is.na(empirically_derived_n) & empirically_derived_n == 0L ~ 0L,
      !is.na(empirically_derived_n) & empirically_derived_n >= 1L ~ 1L,
      TRUE ~ NA_integer_
    ),

    # ======================= CONVENTIONAL ========================

    # 1) Cintura >=90 cm en hombres o >=80 cm en mujeres
    conventional_cintura = case_when(
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA < 90  ~ 0L,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA < 80  ~ 0L,
      TRUE ~ NA_integer_
    ),

    # 2) TG >=150 mg/dL o tratamiento hipolipemiante
    conventional_tg = case_when(
      (!is.na(TG) & TG >= 150) |
        med_lipidos_bin == 1L ~ 1L,

      !is.na(TG) |
        !is.na(med_lipidos_bin) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # 3) HDL bajo segun sexo o tratamiento hipolipemiante
    conventional_hdl = case_when(
      (Sexo == "Male"   & !is.na(HDL) & HDL < 40) |
        (Sexo == "Female" & !is.na(HDL) & HDL < 50) |
        med_lipidos_bin == 1L ~ 1L,

      !is.na(HDL) |
        !is.na(med_lipidos_bin) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # 4) TAS >=130, TAD >=85 o tratamiento antihipertensivo
    conventional_presion = case_when(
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
    conventional_glucosa = case_when(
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

    conventional_bin = case_when(
      !is.na(conventional_n) & conventional_n <= 1L ~ 0L,
      !is.na(conventional_n) & conventional_n >= 2L ~ 1L,
      TRUE ~ NA_integer_
    )
  ) %>%

  # POBLACION ANALITICA: identica a la Tabla 2
  filter(
    !is.na(IMC),
    IMC >= 18.5,
    !is.na(Sexo),
    !is.na(conventional_bin),
    !is.na(empirically_derived_bin)
  )

cat("N analitico (== Tabla 2):", nrow(datos), "\n")
cat("Con edad valida (entra a los modelos):", sum(!is.na(datos$Edad)), "\n")

# ======================== 4. ESPECIFICACIONES ========================
componentes_def <- list(
  conventional = c(
    conventional_presion = "Blood pressure",
    conventional_glucosa = "Glucose / diabetes",
    conventional_cintura = "Waist circumference",
    conventional_tg      = "Triglycerides",
    conventional_hdl     = "Low HDL"
  ),
  empirically_derived = c(
    empirically_derived_presion    = "Blood pressure",
    empirically_derived_diabetes   = "Glucose / diabetes",
    empirically_derived_adiposidad = "Central adiposity (WHR)"
  )
)
def_label <- c(conventional = "Conventional", empirically_derived = "Empirically derived")
outcomes  <- c(CVD = "Cardiovascular disease (CVD)",
               FLD = "Fatty liver disease (FLD)",
               CKD = "Chronic kidney disease (CKD)")

# >>> AJUSTE: edad + sexo (sin IMC) por defecto <<<
covariables <- if (AJUSTAR_IMC) c("Edad", "Sexo", "IMC") else c("Edad", "Sexo")
cat("Covariables de ajuste:", paste(covariables, collapse = " + "), "\n")

# ======================== 5. NUCLEO: una definicion x outcome ========================
all_subsets <- function(x) {
  do.call(c, lapply(0:length(x), function(s) {
    if (s == 0) list(character(0)) else utils::combn(x, s, simplify = FALSE)
  }))
}

analizar <- function(d, outcome, comps, covars) {
  y <- d[[outcome]]

  m_full   <- glm(reformulate(c(comps, covars), outcome), data = d, family = binomial())
  ll_full  <- as.numeric(logLik(m_full))
  roc_full <- roc_fija(y, predict(m_full, type = "response"))
  auc_full <- as.numeric(pROC::auc(roc_full))
  coefs    <- summary(m_full)$coefficients
  vc       <- vcov(m_full)

  ll_null  <- as.numeric(logLik(glm(reformulate("1", outcome), data = d, family = binomial())))
  m_cov    <- glm(reformulate(covars, outcome), data = d, family = binomial())
  roc_cov  <- roc_fija(y, predict(m_cov, type = "response"))
  auc_cov  <- as.numeric(pROC::auc(roc_cov))
  delong_block <- tryCatch(pROC::roc.test(roc_full, roc_cov, method = "delong", paired = TRUE)$p.value,
                           error = function(e) NA_real_)

  clave <- function(S) if (length(S) == 0) "<none>" else paste(sort(S), collapse = "+")
  r2map <- new.env(parent = emptyenv())
  for (S in all_subsets(comps)) {
    m <- glm(reformulate(c(covars, S), outcome), data = d, family = binomial())
    assign(clave(S), 1 - as.numeric(logLik(m)) / ll_null, envir = r2map)
  }
  getR2 <- function(S) get(clave(S), envir = r2map)
  domw <- vapply(comps, function(i) {
    otros <- setdiff(comps, i)
    mean(vapply(0:length(otros), function(s) {
      Ss <- if (s == 0) list(character(0)) else utils::combn(otros, s, simplify = FALSE)
      mean(vapply(Ss, function(S) getR2(c(S, i)) - getR2(S), numeric(1)))
    }, numeric(1)))
  }, numeric(1))

  filas <- lapply(comps, function(cmp) {
    beta <- if (cmp %in% rownames(coefs)) coefs[cmp, "Estimate"] else NA_real_
    se   <- if (cmp %in% rownames(coefs)) sqrt(vc[cmp, cmp])     else NA_real_

    m_red   <- glm(reformulate(c(setdiff(comps, cmp), covars), outcome), data = d, family = binomial())
    ll_red  <- as.numeric(logLik(m_red))
    lr_chi2 <- max(0, 2 * (ll_full - ll_red))
    p_lr    <- pchisq(lr_chi2, df = 1, lower.tail = FALSE)
    roc_red <- roc_fija(y, predict(m_red, type = "response"))
    auc_red <- as.numeric(pROC::auc(roc_red))
    dlp     <- tryCatch(pROC::roc.test(roc_full, roc_red, method = "delong", paired = TRUE)$p.value,
                        error = function(e) NA_real_)

    m_solo   <- glm(reformulate(cmp, outcome), data = d, family = binomial())
    auc_solo <- tryCatch(as.numeric(pROC::auc(roc_fija(y, predict(m_solo, type = "response")))),
                         error = function(e) NA_real_)

    tibble(Component_var = cmp, beta = beta, se = se,
           lr_chi2 = lr_chi2, p_LR = p_lr,
           auc_solo = auc_solo, auc_red = auc_red, dAUC = auc_full - auc_red, delong_p = dlp)
  })

  out <- bind_rows(filas) %>%
    mutate(
      OR = exp(beta), OR_lo = exp(beta - 1.96 * se), OR_hi = exp(beta + 1.96 * se),
      McFadden_inc = unname(domw[Component_var]),
      share_lr = 100 * lr_chi2 / sum(lr_chi2),
      dom_pct  = 100 * McFadden_inc / sum(McFadden_inc),
      auc_full = auc_full
    )
  attr(out, "modelo") <- tibble(
    N = nrow(d), Eventos = sum(y == 1L),
    AUC_covars = auc_cov, AUC_full = auc_full,
    dAUC_block = auc_full - auc_cov, DeLong_p_block = delong_block
  )
  out
}

# ======================== 6. CORRER TODO ========================
res <- list(); mod <- list()
for (def in names(componentes_def)) {
  mapa <- componentes_def[[def]]; comps <- names(mapa)
  for (out in names(outcomes)) {
    d <- datos %>% select(all_of(c(out, comps, covariables))) %>% tidyr::drop_na()
    if (nrow(d) < 1L || length(unique(d[[out]])) < 2L) next
    r <- analizar(d, out, comps, covariables)
    r <- r %>% mutate(
      Definition = unname(def_label[[def]]),
      Outcome    = unname(outcomes[[out]]),
      Outcome_var= out,
      Criterion  = unname(mapa[Component_var])
    )
    res[[paste(def, out)]] <- r
    mod[[paste(def, out)]] <- attr(r, "modelo") %>%
      mutate(Definition = unname(def_label[[def]]), Outcome = unname(outcomes[[out]]), .before = 1)
  }
}
master  <- bind_rows(res)
ord_out <- function(x) factor(x, levels = unname(outcomes))

# ======================== 7. TABLAS ========================
sig <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p)))

tabla_lr <- master %>%
  arrange(Definition, ord_out(Outcome), desc(share_lr)) %>%
  transmute(Definition, Outcome, Criterion,
            `LR chi-square` = round(lr_chi2, 1), df = 1L,
            `p (LR)` = sig(p_LR), `Share, %` = round(share_lr, 1))

tabla_dom <- master %>%
  arrange(Definition, ord_out(Outcome), desc(dom_pct)) %>%
  transmute(Definition, Outcome, Criterion,
            `McFadden R2 increment` = round(McFadden_inc, 4),
            `Dominance weight, %` = round(dom_pct, 1))

tabla_auc <- master %>%
  arrange(Definition, ord_out(Outcome), desc(dAUC)) %>%
  transmute(Definition, Outcome, Criterion,
            `Adjusted OR (95% CI)` = sprintf("%.2f (%.2f-%.2f)", OR, OR_lo, OR_hi),
            `AUC isolated`         = round(auc_solo, 3),
            `AUC full model`       = round(auc_full, 3),
            `AUC without criterion`= round(auc_red, 3),
            `Delta AUC`            = round(dAUC, 3),
            `DeLong p (full vs drop)` = sig(delong_p))

tabla_modelos <- bind_rows(mod) %>%
  arrange(Definition, ord_out(Outcome)) %>%
  transmute(Definition, Outcome, N, Eventos,
            `AUC covariates-only` = round(AUC_covars, 3),
            `AUC full` = round(AUC_full, 3),
            `Delta AUC (criteria block)` = round(dAUC_block, 3),
            `DeLong p (block)` = sig(DeLong_p_block))

etiqueta_ajuste <- if (AJUSTAR_IMC) "age + sex + BMI" else "age + sex"
cat("\n### Ajuste de los modelos:", etiqueta_ajuste, "###\n")
cat("\n===== TABLA 1: LR chi-square (complementaria) =====\n")
print(as.data.frame(tabla_lr), row.names = FALSE)
cat("\n===== TABLA 2: Dominancia general / McFadden R2 (Figura 2a) =====\n")
print(as.data.frame(tabla_dom), row.names = FALSE)
cat("\n===== TABLA 3: Discriminacion por criterio (OR de la Figura 2b, AUC, Delta AUC, DeLong) =====\n")
print(as.data.frame(tabla_auc), row.names = FALSE)
cat("\n===== TABLA 4: Bloque de criterios por definicion x outcome =====\n")
print(as.data.frame(tabla_modelos), row.names = FALSE)

# ======================== 8. FIGURA 2 (HORIZONTAL) ========================
colores_criterio <- c(
  "Blood pressure"          = "#2171B5",
  "Glucose / diabetes"      = "#6A51A3",
  "Waist circumference"     = "#D7301F",
  "Central adiposity (WHR)" = "#F16913",
  "Triglycerides"           = "#238B45",
  "Low HDL"                 = "#A1D99B"
)
niveles_criterio <- c("Blood pressure","Glucose / diabetes","Waist circumference",
                      "Central adiposity (WHR)","Triglycerides","Low HDL")

# Etiquetas compartidas: siglas de outcome y definiciones como A / B
etiquetas_outcome_sigla <- c(
  "Cardiovascular disease (CVD)" = "CVD",
  "Fatty liver disease (FLD)"    = "FLD",
  "Chronic kidney disease (CKD)" = "CKD"
)
etiquetas_definicion_AB <- c(
  "Conventional"        = "Definition A",
  "Empirically derived" = "Definition B"
)

# -- Panel a: contribucion relativa (dominancia general, %) ----------------------
# Barras apiladas A / B dentro de cada outcome; siglas del outcome en franja
# gris debajo de cada par de barras; numeros sin signo de %.
df_dom <- master %>%
  mutate(Pct        = dom_pct,
         Criterion  = factor(Criterion, levels = niveles_criterio),
         Outcome    = factor(Outcome, levels = unname(outcomes)),
         Definition = factor(Definition, levels = c("Conventional","Empirically derived")),
         etiqueta   = ifelse(Pct >= 3, sprintf("%.0f", Pct), ""))

fig_dom <- ggplot(df_dom, aes(x = Definition, y = Pct, fill = Criterion)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.4,
           position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = etiqueta), position = position_stack(vjust = 0.5, reverse = TRUE),
            color = "white", fontface = "bold", size = 5) +          # numeros en barras
  facet_wrap(
    ~ Outcome, ncol = 3,
    strip.position = "bottom",
    labeller = labeller(Outcome = etiquetas_outcome_sigla)
  ) +
  scale_fill_manual(values = colores_criterio, name = "Criterion", breaks = niveles_criterio) +
  scale_x_discrete(labels = c("Conventional" = "Definition\nA", "Empirically derived" = "Definition\nB")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(title = NULL, subtitle = NULL, x = NULL, y = "Relative contribution (%)") +
  theme_minimal(base_size = 16) +
  theme(
    strip.text         = element_text(face = "bold", size = 17),     # CVD / FLD / CKD
    strip.background   = element_rect(fill = "gray92", color = NA),
    strip.placement    = "outside",
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(size = 12.5, face = "bold", lineheight = 0.9),  # Definition A / B
    axis.text.y        = element_text(size = 15),                    # 0 - 100
    axis.title.y       = element_text(size = 16),
    legend.position    = "bottom",
    legend.title       = element_text(size = 16, face = "bold"),
    legend.text        = element_text(size = 15),
    legend.key.size    = unit(18, "pt")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

# -- Panel b: OR ajustados (IC 95%) ----------------------------------------------
# Filas = definicion (A arriba, B abajo); columnas = outcome.
orden_criterio_y <- c("Low HDL","Triglycerides","Blood pressure",
                      "Glucose / diabetes","Central adiposity (WHR)","Waist circumference")
col_def <- c("Conventional" = "gray55", "Empirically derived" = "black")

df_forest <- master %>%
  mutate(
    Criterion  = factor(Criterion, levels = orden_criterio_y),
    Outcome    = factor(Outcome, levels = unname(outcomes)),
    Definition = factor(Definition, levels = c("Conventional","Empirically derived"))
  )

fig_forest <- ggplot(df_forest, aes(x = OR, y = Criterion, color = Definition)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray40") +
  geom_errorbar(orientation = "y", aes(xmin = OR_lo, xmax = OR_hi), width = 0.22, linewidth = 0.9) +
  geom_point(size = 3.6) +
  facet_grid(
    Definition ~ Outcome,
    scales = "free_y",
    space  = "free_y",
    switch = "x",                      # franjas de outcome ABAJO
    labeller = labeller(
      Outcome    = etiquetas_outcome_sigla,
      Definition = etiquetas_definicion_AB
    )
  ) +
  scale_color_manual(values = col_def, guide = "none") +
  scale_x_log10(breaks = c(0.5, 1, 2, 3)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
  labs(title = NULL, subtitle = NULL, x = "OR (95% CI)", y = NULL) +
  theme_bw(base_size = 16) +
  theme(
    panel.border     = element_blank(),                         # sin marco (guia de la revista)
    strip.text       = element_text(face = "bold"),
    strip.text.x     = element_text(face = "bold", size = 17),  # CVD / FLD / CKD
    strip.text.y     = element_text(face = "bold", size = 17),  # A / B
    strip.background = element_rect(fill = "gray92", color = NA),
    strip.placement  = "outside",
    axis.text.y      = element_text(size = 14),                 # nombres de criterio
    axis.text.x      = element_text(size = 15),                 # 1, 2, 3
    axis.title.x     = element_text(size = 16),                 # OR (95% CI)
    panel.grid.minor = element_blank()
  ) +
  coord_cartesian(clip = "off")

# -- Figura compuesta horizontal: a) | b) ----------------------------------------
tema_tag <- theme(
  plot.tag          = element_text(face = "bold", size = 20),
  plot.tag.position = "topleft"
)

figura_2 <-
  ((fig_dom + labs(tag = "A") + tema_tag) |
     (fig_forest + labs(tag = "B") + tema_tag)) +
  patchwork::plot_layout(widths = c(1, 1.15), guides = "collect") &
  theme(
    legend.position      = "bottom",
    legend.justification = "left",
    plot.background      = element_rect(fill = "white", color = NA)
  )

print(figura_2)

# ======================== 9. EXPORTACION PDF (unico archivo) ========================
# Tamanos de texto absolutos (puntos): el lienzo de 19 x 8.1 pulgadas conserva
# la proporcion de la version horizontal revisada. Si al reducir la figura se
# ve chico el texto, reducir ancho y alto en la misma proporcion.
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

guardar_figura(figura_2, "Figure_2", ancho = 19, alto = 8.1)
