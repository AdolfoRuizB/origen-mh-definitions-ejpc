############################################################
# SUPPLEMENTARY FIGURE S2 (y datos de componentes alterados)
# Manuscrito MH - European Journal of Preventive Cardiology
#
# Objetivo: sustituir "data not shown" en la Discusion por datos sobre la
# frecuencia de cada componente alterado de las Definiciones A y B.
#
#   1. Preparacion de datos (identica a Tabla 1 y Figuras 1-5)
#   2. Datos para Supplementary Table 5 (solo consola)
#        2.1 Prevalencia de cada componente alterado: total, IMC y sexo
#        2.2 Numero de componentes alterados por participante
#        2.3 Combinaciones de componentes alterados (datos de la figura)
#   3. Supplementary Figure 2 (graficas tipo UpSet)
#        a) Definition A   b) Definition B   y figura compuesta a-b
#
# "Componente alterado" = el participante NO cumple el criterio de salud
# metabolica (p. ej., cintura >=90/80 cm). Porcentajes sobre la N analitica.
# Definicion A = MetS armonizado (Conventional); B = Zembic (Empirically derived)
# Solo imprime en consola y muestra las figuras. No guarda archivos. ASCII puro.
#
# R 4.5.3.
############################################################

# == 0. PAQUETES Y CONFIGURACION ===============================================

pkgs <- c("dplyr", "readr", "stringr", "tidyr", "tibble", "ggplot2", "patchwork")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
invisible(lapply(pkgs, library, character.only = TRUE))

options(width = 250, dplyr.summarise.inform = FALSE)

# Ruta al archivo de cuestionario de oriGen (solicitar acceso; ver README).
ruta_base       <- "path/to/CUESTIONARIO_oriGen-100k_v1.tsv"
ANIO_REFERENCIA <- 2025L

# Opciones de la figura
INCLUIR_CERO      <- FALSE   # TRUE = agrega la barra de participantes sin componentes alterados
MOSTRAR_TAMANIO   <- TRUE    # TRUE = panel izquierdo con % de cada componente alterado
COLOR_BARRA       <- "#9E9AC8"
COLOR_PUNTO_SI    <- "gray10"
COLOR_PUNTO_NO    <- "gray85"

base <- read_tsv(ruta_base, show_col_types = FALSE)

# == FUNCIONES AUXILIARES =======================================================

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

titulo <- function(txt) {
  cat("\n\n", strrep("=", 100), "\n", txt, "\n", strrep("=", 100), "\n", sep = "")
}
subtitulo <- function(txt) cat("\n---", txt, "---\n")
imprimir  <- function(df) print(as.data.frame(df), row.names = FALSE, right = FALSE)

fmt_n <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

fmt_np <- function(x) {
  tot <- sum(!is.na(x))
  if (tot == 0) return(NA_character_)
  n <- sum(x == 1L, na.rm = TRUE)
  sprintf("%s (%.1f%%)", fmt_n(n), 100 * n / tot)
}

fmt_np_nivel <- function(x, nivel) {
  tot <- sum(!is.na(x))
  if (tot == 0) return(NA_character_)
  n <- sum(x == nivel, na.rm = TRUE)
  sprintf("%s (%.1f%%)", fmt_n(n), 100 * n / tot)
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

p_chi_grp <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  tt <- table(as.character(x[ok]), as.character(g[ok]))
  if (nrow(tt) < 2 || ncol(tt) < 2) return(NA_real_)
  suppressWarnings(tryCatch(chisq.test(tt)$p.value, error = function(e) NA_real_))
}

# == 1. PREPARACION DE DATOS ====================================================

titulo("1. PREPARACION DE DATOS Y AUDITORIA DE N")

datos <- base %>%
  transmute(
    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    Sexo = case_when(
      SEXO_RAW %in% c("H", "HOMBRE", "MASCULINO", "MALE", "MAN")        ~ "Male",
      SEXO_RAW %in% c("M", "MUJER", "F", "FEMENINO", "FEMALE", "WOMAN") ~ "Female",
      TRUE ~ NA_character_
    ),
    IMC         = suppressWarnings(as.numeric(ANTROPOMETRIA.IMC)),
    CINTURA     = suppressWarnings(as.numeric(ANTROPOMETRIA.CIRCUNFERENCIA_CINTURA)),
    ICC         = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    TG          = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    HDL         = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    TAS         = suppressWarnings(as.numeric(METABOLICOS.SISTOLICA)),
    TAD         = suppressWarnings(as.numeric(METABOLICOS.DIASTOLICA)),
    AYUNO_HORAS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSA_RAW = suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)),

    diabetes           = safe_bool(HISTORIA_MEDICA.DIABETES),
    diabetes_tipo1     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO1),
    diabetes_tipo2     = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO2),
    pastillas_glucosa  = safe_bool(HISTORIA_MEDICA.PASTILL_CONTROL_AZUCAR),
    insulina_glucosa   = safe_bool(HISTORIA_MEDICA.INSULINA_CONTROL_AZUCAR),
    tratamiento_azucar = safe_bool(HISTORIA_MEDICA.TRATAMIENTO_AZUCAR),
    medicamento_presion = safe_bool(HISTORIA_MEDICA.PASTILLAS_PRESION_ALTA),
    med_lipidos_bin     = safe_bool(HISTORIA_MEDICA.TRATA_MEDICAMENTO)
  ) %>%
  mutate(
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
    GLUCOSA = if_else(!is.na(AYUNO_HORAS) & AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),

    ESTADO_PESO = case_when(
      IMC >= 18.5 & IMC < 25 ~ "Normal weight",
      IMC >= 25   & IMC < 30 ~ "Overweight",
      IMC >= 30              ~ "Obesity",
      TRUE                   ~ NA_character_
    ),

    # -- Definicion B (Zembic) --------------------------------------------------
    B_diabetes = case_when(diabetes == 1L ~ 1L, diabetes == 0L ~ 0L, TRUE ~ NA_integer_),
    B_presion = case_when(
      (!is.na(TAS) & TAS >= 130) | medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(medicamento_presion)              ~ 0L,
      TRUE ~ NA_integer_
    ),
    B_icc = case_when(
      Sexo == "Female" & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      Sexo == "Female" & !is.na(ICC) & ICC < 0.95  ~ 0L,
      Sexo == "Male"   & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      Sexo == "Male"   & !is.na(ICC) & ICC < 1.03  ~ 0L,
      TRUE ~ NA_integer_
    ),
    B_validos = rowSums(!is.na(cbind(B_diabetes, B_presion, B_icc))),
    B_n  = if_else(B_validos == 3L, B_diabetes + B_presion + B_icc, NA_integer_),
    MH_B = case_when(!is.na(B_n) & B_n == 0L ~ "MH", !is.na(B_n) & B_n >= 1L ~ "MUH",
                     TRUE ~ NA_character_),

    # -- Definicion A (MetS armonizado) -----------------------------------------
    A_cintura = case_when(
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA < 90  ~ 0L,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA < 80  ~ 0L,
      TRUE ~ NA_integer_
    ),
    A_tg = case_when(
      (!is.na(TG) & TG >= 150) | med_lipidos_bin == 1L ~ 1L,
      !is.na(TG) | !is.na(med_lipidos_bin)             ~ 0L,
      TRUE ~ NA_integer_
    ),
    A_hdl = case_when(
      (Sexo == "Male"   & !is.na(HDL) & HDL < 40) |
        (Sexo == "Female" & !is.na(HDL) & HDL < 50) |
        med_lipidos_bin == 1L ~ 1L,
      !is.na(HDL) | !is.na(med_lipidos_bin) ~ 0L,
      TRUE ~ NA_integer_
    ),
    A_presion = case_when(
      (!is.na(TAS) & TAS >= 130) | (!is.na(TAD) & TAD >= 85) |
        medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(TAD) | !is.na(medicamento_presion) ~ 0L,
      TRUE ~ NA_integer_
    ),
    A_glucosa = case_when(
      (!is.na(GLUCOSA) & GLUCOSA >= 100) |
        diabetes == 1L | diabetes_tipo1 == 1L | diabetes_tipo2 == 1L |
        pastillas_glucosa == 1L | insulina_glucosa == 1L |
        tratamiento_azucar == 1L ~ 1L,
      !is.na(GLUCOSA) | !is.na(diabetes) | !is.na(diabetes_tipo1) |
        !is.na(diabetes_tipo2) | !is.na(pastillas_glucosa) |
        !is.na(insulina_glucosa) | !is.na(tratamiento_azucar) ~ 0L,
      TRUE ~ NA_integer_
    ),
    A_validos = rowSums(!is.na(cbind(A_cintura, A_tg, A_hdl, A_presion, A_glucosa))),
    A_n  = if_else(A_validos == 5L, A_cintura + A_tg + A_hdl + A_presion + A_glucosa,
                   NA_integer_),
    MH_A = case_when(!is.na(A_n) & A_n <= 1L ~ "MH", !is.na(A_n) & A_n >= 2L ~ "MUH",
                     TRUE ~ NA_character_)
  ) %>%
  # Poblacion analitica (identica a Tabla 1)
  filter(!is.na(IMC), IMC >= 18.5, !is.na(Sexo), !is.na(MH_A), !is.na(MH_B)) %>%
  mutate(ESTADO_PESO = factor(ESTADO_PESO, levels = c("Normal weight", "Overweight", "Obesity")))

N_final <- nrow(datos)

auditoria <- tibble(
  Grupo = c("Total", "MH A", "MUH A", "MH B", "MUH B"),
  N_obtenido = c(N_final, sum(datos$MH_A == "MH"), sum(datos$MH_A == "MUH"),
                 sum(datos$MH_B == "MH"), sum(datos$MH_B == "MUH")),
  N_manuscrito = c(94713, 14169, 80544, 27191, 67522)
) %>% mutate(Coincide = N_obtenido == N_manuscrito)
imprimir(auditoria)

# Componentes y etiquetas (en ingles, para tabla y figura)
comps_A <- c(
  A_cintura = "Elevated waist circumference",
  A_tg      = "Elevated triglycerides",
  A_hdl     = "Low HDL cholesterol",
  A_presion = "Elevated blood pressure",
  A_glucosa = "Elevated glucose or diabetes"
)
comps_B <- c(
  B_icc      = "Elevated waist-to-hip ratio",
  B_presion  = "Elevated systolic blood pressure",
  B_diabetes = "Diabetes"
)

# == 2. DATOS PARA SUPPLEMENTARY TABLE 5 ========================================

titulo("2. DATOS PARA SUPPLEMENTARY TABLE 5")
cat("  Abnormal component = criterion not met. Percentages over participants in each column.\n")
cat("  p: chi-square test across BMI categories and between sexes.\n")

idx_nw <- datos$ESTADO_PESO == "Normal weight"
idx_ow <- datos$ESTADO_PESO == "Overweight"
idx_ob <- datos$ESTADO_PESO == "Obesity"
idx_m  <- datos$Sexo == "Male"
idx_f  <- datos$Sexo == "Female"

encabezados <- c(
  "Component",
  paste0("Overall (N=", fmt_n(N_final), ")"),
  paste0("Normal weight (n=", fmt_n(sum(idx_nw)), ")"),
  paste0("Overweight (n=", fmt_n(sum(idx_ow)), ")"),
  paste0("Obesity (n=", fmt_n(sum(idx_ob)), ")"),
  "p (BMI)",
  paste0("Men (n=", fmt_n(sum(idx_m)), ")"),
  paste0("Women (n=", fmt_n(sum(idx_f)), ")"),
  "p (sex)"
)

# -- 2.1 Prevalencia de cada componente alterado --------------------------------
tabla_componentes <- function(comps, def_label) {
  filas <- bind_rows(lapply(names(comps), function(v) {
    x <- datos[[v]]
    tibble(
      Component = paste0("  ", comps[[v]]),
      Overall = fmt_np(x),
      NW = fmt_np(x[idx_nw]), OW = fmt_np(x[idx_ow]), OB = fmt_np(x[idx_ob]),
      p_bmi = fmt_p(p_chi_grp(x, datos$ESTADO_PESO)),
      Men = fmt_np(x[idx_m]), Women = fmt_np(x[idx_f]),
      p_sex = fmt_p(p_chi_grp(x, datos$Sexo))
    )
  }))
  cab <- tibble(Component = def_label, Overall = "", NW = "", OW = "", OB = "",
                p_bmi = "", Men = "", Women = "", p_sex = "")
  bind_rows(cab, filas)
}

subtitulo("2.1 Abnormal components, n (%)")
t5a <- bind_rows(
  tabla_componentes(comps_A, "Definition A (harmonised metabolic syndrome criteria)"),
  tabla_componentes(comps_B, "Definition B (empirically derived criteria)")
)
names(t5a) <- encabezados
imprimir(t5a)

# -- 2.2 Numero de componentes alterados -----------------------------------------
tabla_numero <- function(var_n, max_n, def_label) {
  x <- datos[[var_n]]
  filas <- bind_rows(lapply(0:max_n, function(k) {
    tibble(
      Component = paste0("  ", k, if (k == 1) " abnormal component" else " abnormal components"),
      Overall = fmt_np_nivel(x, k),
      NW = fmt_np_nivel(x[idx_nw], k), OW = fmt_np_nivel(x[idx_ow], k),
      OB = fmt_np_nivel(x[idx_ob], k),
      p_bmi = if (k == 0) fmt_p(p_chi_grp(x, datos$ESTADO_PESO)) else "",
      Men = fmt_np_nivel(x[idx_m], k), Women = fmt_np_nivel(x[idx_f], k),
      p_sex = if (k == 0) fmt_p(p_chi_grp(x, datos$Sexo)) else ""
    )
  }))
  cab <- tibble(Component = def_label, Overall = "", NW = "", OW = "", OB = "",
                p_bmi = "", Men = "", Women = "", p_sex = "")
  bind_rows(cab, filas)
}

subtitulo("2.2 Number of abnormal components per participant, n (%)")
cat("  Definition A: MH = 0-1 abnormal components. Definition B: MH = 0 abnormal components.\n")
cat("  p corresponde a la distribucion completa (una p por definicion).\n")
t5b <- bind_rows(
  tabla_numero("A_n", 5, "Definition A"),
  tabla_numero("B_n", 3, "Definition B")
)
names(t5b) <- encabezados
imprimir(t5b)

# -- 2.3 Combinaciones (datos de la figura) --------------------------------------
combinaciones <- function(comps) {
  m <- as.data.frame(datos[, names(comps)])
  clave <- do.call(paste0, m)
  out <- tibble(clave = clave) %>% count(clave, name = "n") %>%
    mutate(pct = 100 * n / N_final)
  for (j in seq_along(comps)) out[[names(comps)[j]]] <- as.integer(substr(out$clave, j, j))
  out$n_comp <- rowSums(out[, names(comps), drop = FALSE])
  out$Combination <- apply(out[, names(comps), drop = FALSE], 1, function(r) {
    s <- unname(comps[names(comps)[r == 1L]])
    if (length(s) == 0) "None" else paste(s, collapse = " + ")
  })
  out %>% arrange(desc(n))
}

comb_A <- combinaciones(comps_A)
comb_B <- combinaciones(comps_B)

subtitulo("2.3a Combinations of abnormal components - Definition A (ordered by frequency)")
imprimir(comb_A %>% transmute(Rank = row_number(), Combination,
                              `Number of components` = n_comp,
                              `n (%)` = sprintf("%s (%.1f%%)", fmt_n(n), pct)))

subtitulo("2.3b Combinations of abnormal components - Definition B (ordered by frequency)")
imprimir(comb_B %>% transmute(Rank = row_number(), Combination,
                              `Number of components` = n_comp,
                              `n (%)` = sprintf("%s (%.1f%%)", fmt_n(n), pct)))

subtitulo("2.4 Componente alterado mas frecuente por definicion (verificacion del texto)")
rank_comp <- bind_rows(
  tibble(Definition = "A", Component = unname(comps_A),
         n = vapply(names(comps_A), function(v) sum(datos[[v]] == 1L), numeric(1))),
  tibble(Definition = "B", Component = unname(comps_B),
         n = vapply(names(comps_B), function(v) sum(datos[[v]] == 1L), numeric(1)))
) %>%
  group_by(Definition) %>% arrange(desc(n), .by_group = TRUE) %>%
  mutate(Rank = row_number(), Pct = sprintf("%.1f%%", 100 * n / N_final), n = fmt_n(n)) %>%
  ungroup() %>% select(Definition, Rank, Component, n, Pct)
imprimir(rank_comp)

# == 3. SUPPLEMENTARY FIGURE 2 (UPSET) ==========================================

titulo("3. SUPPLEMENTARY FIGURE 2")

hacer_upset <- function(comb, comps, incluir_cero = INCLUIR_CERO,
                        mostrar_tamanio = MOSTRAR_TAMANIO, tam_etiqueta = 2.6) {
  df <- comb
  if (!incluir_cero) df <- df %>% filter(n_comp > 0)
  df <- df %>% arrange(desc(n)) %>% mutate(x = row_number())
  n_x <- nrow(df)
  lims_x <- c(0.5, n_x + 0.5)

  # Panel de barras (combinaciones)
  p_bar <- ggplot(df, aes(x = x, y = pct)) +
    geom_col(fill = COLOR_BARRA, color = "gray30", linewidth = 0.25, width = 0.7) +
    geom_text(aes(label = sprintf("%.1f%%", pct)),
              vjust = -0.25, size = tam_etiqueta, lineheight = 0.85, color = "gray20") +
    scale_x_continuous(limits = lims_x, expand = c(0, 0)) +
    scale_y_continuous(labels = function(v) paste0(v, "%"),
                       expand = expansion(mult = c(0, 0.22))) +
    labs(x = NULL, y = "Participants (%)") +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(),
          axis.title.y = element_text(size = 11, margin = margin(r = 6)),
          plot.margin = margin(5, 5, 0, 5))

  # Panel de matriz de puntos
  niveles_y <- rev(unname(comps))
  mat <- bind_rows(lapply(names(comps), function(v) {
    tibble(x = df$x, Component = comps[[v]], present = df[[v]] == 1L)
  })) %>% mutate(Component = factor(Component, levels = niveles_y))
  seg <- mat %>% filter(present) %>%
    mutate(yy = as.integer(Component)) %>%
    group_by(x) %>% summarise(y_min = min(yy), y_max = max(yy), .groups = "drop") %>%
    filter(y_max > y_min)
  franjas <- tibble(yy = seq_along(niveles_y)) %>% filter(yy %% 2 == 0)

  p_mat <- ggplot(mat, aes(x = x, y = Component)) +
    geom_rect(data = franjas, inherit.aes = FALSE,
              aes(xmin = lims_x[1], xmax = lims_x[2], ymin = yy - 0.5, ymax = yy + 0.5),
              fill = "gray96") +
    geom_segment(data = seg, inherit.aes = FALSE,
                 aes(x = x, xend = x, y = y_min, yend = y_max),
                 linewidth = 0.8, color = COLOR_PUNTO_SI) +
    geom_point(aes(color = present), size = 3) +
    scale_color_manual(values = c(`TRUE` = COLOR_PUNTO_SI, `FALSE` = COLOR_PUNTO_NO),
                       guide = "none") +
    scale_x_continuous(limits = lims_x, expand = c(0, 0)) +
    scale_y_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_blank(), panel.grid = element_blank(),
          axis.text.y = element_text(size = 10, color = "gray15"),
          plot.margin = margin(0, 5, 5, 5))

  if (!mostrar_tamanio) {
    return(p_bar / p_mat + plot_layout(heights = c(2.2, 0.28 * length(comps) + 0.2)))
  }

  # Panel izquierdo: % de participantes con cada componente alterado
  tam <- tibble(
    Component = factor(unname(comps), levels = niveles_y),
    pct = vapply(names(comps), function(v) 100 * sum(datos[[v]] == 1L) / N_final, numeric(1))
  )
  p_tam <- ggplot(tam, aes(x = pct, y = Component)) +
    geom_col(fill = "gray55", width = 0.6) +
    geom_text(aes(label = sprintf("%.1f%%", pct)), hjust = 1.1, size = 2.8, color = "gray20") +
    scale_x_reverse(expand = expansion(mult = c(0.35, 0)),
                    labels = function(v) paste0(v, "%")) +
    scale_y_discrete(drop = FALSE) +
    labs(x = "Participants with\nabnormal component (%)", y = NULL) +
    theme_minimal(base_size = 9) +
    theme(axis.text.y = element_blank(), panel.grid = element_blank(),
          axis.title.x = element_text(size = 8.5), axis.text.x = element_text(size = 7.5),
          plot.margin = margin(0, 0, 5, 5))

  diseno <- "
  AB
  CD
  "
  plot_spacer() + p_bar + p_tam + p_mat +
    plot_layout(design = diseno, widths = c(1.1, 5),
                heights = c(2.2, 0.28 * length(comps) + 0.2))
}

fig_A <- hacer_upset(comb_A, comps_A)
fig_B <- hacer_upset(comb_B, comps_B, tam_etiqueta = 3.2)

print(fig_A)
print(fig_B)

# Figura compuesta: a) Definition A, b) Definition B
etiqueta_panel <- function(p, tag) {
  wrap_elements(full = p) +
    labs(tag = tag) +
    theme(plot.tag = element_text(size = 14, face = "bold"),
          plot.tag.position = c(0.005, 0.985))
}
fig_supp2 <- etiqueta_panel(fig_A, "A") / etiqueta_panel(fig_B, "B") +
  plot_layout(heights = c(1.15, 1))
print(fig_supp2)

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

guardar_figura(fig_supp2, "Supplementary_Figure_S2", ancho = 14, alto = 12)

# Tamano sugerido al exportar desde RStudio (Export > Save as PDF/Image):
#   fig_A: 14 x 6.5 in | fig_B: 9 x 5.5 in | fig_supp2 (compuesta): 14 x 12 in

cat("\nListo. Copia la salida de las secciones 2.1 a 2.4 (frecuencia de componentes alterados, citada en la Discusion).\n")
