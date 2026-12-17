############################################################
# FIGURA 1 (VERSION REVISADA). SOLO ALLUVIAL, CON PORCENTAJES
# Definition A (Conventional) vs Definition B (Empirically derived)
# Normal weight, Overweight, Obesity y Total. Excluye bajo peso (IMC < 18.5)
#
# Version 04/11/2026 (v9)
# Cambios respecto a v8 (04/11/2026):
#   * Todas las etiquetas de porcentaje se muestran en BLANCO:
#       - % de los flujos discordantes (antes gris oscuro "gray15").
#       - Etiquetas externas de bloques pequenos (antes gris "gray20").
#       - Las etiquetas dentro de los bloques ya eran blancas.
#   * Los colores quedan como parametros (color_flujos, color_externas)
#     en la seccion de configuracion, por si se quiere revertir.
# Cambios de v8 respecto a v7 (28/10/2026):
#   * Los flujos discordantes muestran SOLO el porcentaje.
#   * A MH -> B MUH : % a la DERECHA del bloque de Definition A.
#   * A MUH -> B MH : % a la IZQUIERDA del bloque de Definition B.
#   * Sin etiquetas arriba de la grafica (margen superior reducido).
# El procesamiento de datos, filtros y definiciones son identicos a
# la version previa de este script
#
# R 4.5.3.
############################################################

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(ggplot2)
library(ggalluvial)
library(patchwork)

# Ruta al archivo de cuestionario de oriGen (solicitar acceso; ver README).
ruta_base <- "path/to/CUESTIONARIO_oriGen-100k_v1.tsv"
base      <- read_tsv(ruta_base, show_col_types = FALSE)

# -- Funciones auxiliares -----------------------------------------------------

normalizar_texto <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- iconv(x, from = "", to = "UTF-8", sub = "")
  x <- trimws(x)
  x <- str_to_upper(x)
  x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT", sub = "")
  gsub("[[:space:]]+", " ", x)
}

# 1 = si/verdadero; 0 = no/falso; NA = no interpretable.
# (Las respuestas con acento se convierten a ASCII en normalizar_texto,
#  por lo que "SI" cubre tambien la version acentuada.)
safe_bool <- function(x) {
  y <- normalizar_texto(x)
  case_when(
    y %in% c("TRUE", "VERDADERO", "SI", "1", "YES") ~ 1L,
    y %in% c("FALSE", "FALSO", "NO", "0")           ~ 0L,
    TRUE                                             ~ NA_integer_
  )
}

# Limpieza por rango fisiologico: fuera de [lo, hi] -> NA.
clip_rango <- function(x, lo, hi) {
  if_else(!is.na(x) & x >= lo & x <= hi, x, NA_real_)
}

# -- Preparacion de datos (identica al script del 22/09/2026) -----------------

datos <- base %>%
  transmute(
    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    SEXO = case_when(
      SEXO_RAW %in% c("H", "HOMBRE", "MASCULINO", "MALE", "MAN")        ~ "HOMBRE",
      SEXO_RAW %in% c("M", "MUJER", "F", "FEMENINO", "FEMALE", "WOMAN") ~ "MUJER",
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
    # Glucosa cuantitativa solo con ayuno >= 8 h
    GLUCOSA = if_else(!is.na(AYUNO_HORAS) & AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),

    ESTADO_PESO = case_when(
      IMC >= 18.5 & IMC < 25 ~ "Normal weight",
      IMC >= 25   & IMC < 30 ~ "Overweight",
      IMC >= 30              ~ "Obesity",
      TRUE                   ~ NA_character_
    ),

    # ===================== EMPIRICALLY DERIVED (Definition B) ==============
    # MUH si presenta >= 1 de 3 criterios.

    empirically_derived_diabetes = case_when(
      diabetes == 1L ~ 1L,
      diabetes == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),

    empirically_derived_presion = case_when(
      (!is.na(TAS) & TAS >= 130) | medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(medicamento_presion)              ~ 0L,
      TRUE ~ NA_integer_
    ),

    empirically_derived_icc = case_when(
      SEXO == "MUJER"  & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      SEXO == "MUJER"  & !is.na(ICC) & ICC <  0.95 ~ 0L,
      SEXO == "HOMBRE" & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      SEXO == "HOMBRE" & !is.na(ICC) & ICC <  1.03 ~ 0L,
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

    empirically_derived_bin = case_when(
      !is.na(empirically_derived_n) & empirically_derived_n == 0L ~ 0L,
      !is.na(empirically_derived_n) & empirically_derived_n >= 1L ~ 1L,
      TRUE ~ NA_integer_
    ),

    # ======================== CONVENTIONAL (Definition A) ==================
    # MH = 0-1 criterios; MUH = >= 2 criterios.

    conventional_cintura = case_when(
      SEXO == "HOMBRE" & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      SEXO == "HOMBRE" & !is.na(CINTURA) & CINTURA <  90 ~ 0L,
      SEXO == "MUJER"  & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      SEXO == "MUJER"  & !is.na(CINTURA) & CINTURA <  80 ~ 0L,
      TRUE ~ NA_integer_
    ),

    conventional_tg = case_when(
      (!is.na(TG) & TG >= 150) | med_lipidos_bin == 1L ~ 1L,
      !is.na(TG) | !is.na(med_lipidos_bin)             ~ 0L,
      TRUE ~ NA_integer_
    ),

    conventional_hdl = case_when(
      (SEXO == "HOMBRE" & !is.na(HDL) & HDL < 40) |
        (SEXO == "MUJER" & !is.na(HDL) & HDL < 50) |
        med_lipidos_bin == 1L ~ 1L,
      !is.na(HDL) | !is.na(med_lipidos_bin) ~ 0L,
      TRUE ~ NA_integer_
    ),

    conventional_presion = case_when(
      (!is.na(TAS) & TAS >= 130) |
        (!is.na(TAD) & TAD >= 85) |
        medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(TAD) | !is.na(medicamento_presion) ~ 0L,
      TRUE ~ NA_integer_
    ),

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

  # Misma poblacion analitica de la Tabla 2
  filter(
    !is.na(IMC),
    IMC >= 18.5,
    !is.na(SEXO),
    !is.na(conventional_bin),
    !is.na(empirically_derived_bin)
  ) %>%
  mutate(
    ESTADO_PESO = factor(ESTADO_PESO,
                         levels = c("Normal weight", "Overweight", "Obesity"))
  )

cat("\nN total:", nrow(datos), "\n")

stopifnot(
  sum(datos$conventional_bin == 0L) + sum(datos$conventional_bin == 1L) == nrow(datos),
  sum(datos$empirically_derived_bin == 0L) + sum(datos$empirically_derived_bin == 1L) == nrow(datos),
  sum(!is.na(datos$ESTADO_PESO)) == nrow(datos)
)

# ==============================================================================
# CONFIGURACION DE LA FIGURA
# ==============================================================================

orden_paneles <- c("Normal weight", "Overweight", "Obesity", "Total")

estratos <- list(
  list(label = "Normal weight", df = datos %>% filter(ESTADO_PESO == "Normal weight")),
  list(label = "Overweight",    df = datos %>% filter(ESTADO_PESO == "Overweight")),
  list(label = "Obesity",       df = datos %>% filter(ESTADO_PESO == "Obesity")),
  list(label = "Total",         df = datos)
)
names(estratos) <- vapply(estratos, function(e) e$label, character(1))

colores_estado <- c("MH" = "#6ABF69", "MUH" = "#F4A460")

# Etiquetas del eje X (Conventional -> A ; Empirically derived -> B)
etiquetas_definicion <- c("Definition A", "Definition B")

# Etiquetas de panel
etiquetas_paneles <- c("A", "B", "C", "D")

# Simbolo "%" en las etiquetas numericas
mostrar_simbolo_pct <- TRUE

# Ubicacion de la etiqueta de cada bloque segun su altura (% del panel):
#   >= umbral_dos_lineas  -> dentro, en dos lineas ("MH" / "44.1%")
#   >= umbral_una_linea   -> dentro, en una linea ("MH 4.2%"), letra menor
#   <  umbral_una_linea   -> fuera del bloque (izquierda de A / derecha de B)
umbral_dos_lineas <- 9
umbral_una_linea  <- 3.5

# Tamanos de texto
tam_bloque <- 3.4   # etiqueta MH/MUH + % dentro de los bloques
tam_flujo  <- 3.2   # % de los flujos discordantes

# Colores del texto de las etiquetas (todas en blanco en v9)
color_bloques  <- "white"   # etiquetas dentro de los bloques
color_flujos   <- "white"   # % de los flujos discordantes (v8: "gray15")
color_externas <- "white"   # etiquetas externas de bloques pequenos (v8: "gray20")
# NOTA: las etiquetas externas quedan fuera del bloque, sobre fondo blanco.
# Si algun estrato tiene un bloque < umbral_una_linea, esa etiqueta no se
# vera en blanco; en ese caso usar color_externas <- "gray20" o bajar
# umbral_una_linea para que la etiqueta quede dentro del bloque.

# Separacion horizontal (unidades del eje X) entre el borde del bloque y el %
# del flujo discordante. Mas chico = mas pegado al bloque.
separacion_flujo <- 0.02

# Ancho de los bloques A y B
ancho_bloque <- 1/4

# Margen superior de cada panel (pt). Ya no hay etiquetas arriba de la grafica.
margen_superior <- 12

fmt_pct <- function(x) {
  paste0(formatC(x, format = "f", digits = 1),
         if (mostrar_simbolo_pct) "%" else "")
}

# ==============================================================================
# CALCULOS: celdas de la tabla cruzada A x B por estrato
# ==============================================================================

tabla_celdas <- function(df) {
  N <- nrow(df)
  df %>%
    mutate(
      A = factor(if_else(conventional_bin        == 0L, "MH", "MUH"), levels = c("MH", "MUH")),
      B = factor(if_else(empirically_derived_bin == 0L, "MH", "MUH"), levels = c("MH", "MUH"))
    ) %>%
    count(A, B, name = "n", .drop = FALSE) %>%
    mutate(
      N          = N,
      pct        = 100 * n / N,      # sin redondear: la pila suma 100
      discordant = A != B
    )
}

celdas <- lapply(estratos, function(e) tabla_celdas(e$df))

# ==============================================================================
# FUNCION: alluvial con porcentajes
# ==============================================================================
# Las posiciones de las etiquetas se toman del propio grafico ya construido
# (layer_data), asi coinciden exactamente con los bloques y los flujos
# dibujados por ggalluvial, sin calcular apilamientos a mano.
#
# Flujos discordantes (solo el %):
#   A MH  -> B MUH : a la derecha del bloque de Definition A, a la altura del
#                    centro del flujo en Definition A (donde nace la curva).
#   A MUH -> B MH  : a la izquierda del bloque de Definition B, a la altura
#                    del centro del flujo en Definition B (donde llega la curva).

hacer_alluvial <- function(cel, etiqueta_estrato, etiqueta_panel, mostrar_eje_y) {

  cel <- cel %>% mutate(Panel_label = etiqueta_estrato)

  base_plot <- ggplot(cel, aes(axis1 = A, axis2 = B, y = pct)) +
    geom_alluvium(aes(fill = A), alpha = 0.6, width = ancho_bloque) +
    geom_stratum(aes(fill = after_stat(stratum)), width = ancho_bloque,
                 color = "white", linewidth = 0.6)

  # -- Posiciones de los bloques --
  # suppressWarnings: ggalluvial avisa "Some strata appear at multiple axes"
  # porque MH y MUH existen en ambos ejes. Es esperado y no afecta el grafico.
  ld_str <- suppressWarnings(layer_data(base_plot, 2)) %>%
    transmute(
      x, ymin, ymax,
      estado = as.character(stratum),
      alto   = ymax - ymin,
      y_mid  = (ymin + ymax) / 2
    ) %>%
    mutate(
      tipo = case_when(
        alto >= umbral_dos_lineas ~ "dos_lineas",
        alto >= umbral_una_linea  ~ "una_linea",
        TRUE                      ~ "externa"
      ),
      etiqueta = if_else(tipo == "dos_lineas",
                         paste0(estado, "\n", fmt_pct(alto)),
                         paste0(estado, " ", fmt_pct(alto))),
      # Etiquetas externas: a la izquierda de A y a la derecha de B
      x_lab = case_when(
        tipo != "externa" ~ x,
        x < 1.5           ~ x - ancho_bloque / 2 - 0.03,
        TRUE              ~ x + ancho_bloque / 2 + 0.03
      ),
      hjust = case_when(tipo != "externa" ~ 0.5, x < 1.5 ~ 1, TRUE ~ 0)
    )

  # -- Posiciones de los flujos discordantes --
  ld_flu <- suppressWarnings(layer_data(base_plot, 1))
  # Cada alluvium tiene una fila en x = 1 (A) y otra en x = 2 (B)
  flujos <- ld_flu %>%
    arrange(alluvium, x) %>%
    group_by(alluvium) %>%
    summarise(
      A       = as.character(stratum[x == 1]),
      B       = as.character(stratum[x == 2]),
      y_A     = (ymin[x == 1] + ymax[x == 1]) / 2,   # centro del flujo en A
      y_B     = (ymin[x == 2] + ymax[x == 2]) / 2,   # centro del flujo en B
      pct     = ymax[x == 1] - ymin[x == 1],
      .groups = "drop"
    ) %>%
    filter(A != B, pct > 0) %>%
    mutate(
      etiqueta = fmt_pct(pct),
      x_lab = if_else(A == "MH",
                      1 + ancho_bloque / 2 + separacion_flujo,   # derecha de A
                      2 - ancho_bloque / 2 - separacion_flujo),  # izquierda de B
      y_lab = if_else(A == "MH", y_A, y_B),
      hjust = if_else(A == "MH", 0, 1)
    )

  base_plot +
    geom_text(
      data = ld_str %>% filter(tipo == "dos_lineas"),
      aes(x = x_lab, y = y_mid, label = etiqueta),
      inherit.aes = FALSE,
      size = tam_bloque, fontface = "bold", color = color_bloques, lineheight = 0.9
    ) +
    geom_text(
      data = ld_str %>% filter(tipo == "una_linea"),
      aes(x = x_lab, y = y_mid, label = etiqueta),
      inherit.aes = FALSE,
      size = tam_bloque * 0.75, fontface = "bold", color = color_bloques
    ) +
    geom_text(
      data = ld_str %>% filter(tipo == "externa"),
      aes(x = x_lab, y = y_mid, label = etiqueta, hjust = hjust),
      inherit.aes = FALSE,
      size = tam_bloque * 0.85, fontface = "bold", color = color_externas
    ) +
    geom_text(
      data = flujos,
      aes(x = x_lab, y = y_lab, label = etiqueta, hjust = hjust),
      inherit.aes = FALSE, vjust = 0.5,
      size = tam_flujo, fontface = "bold", color = color_flujos
    ) +
    scale_x_discrete(
      limits = c("A", "B"),
      labels = etiquetas_definicion,
      expand = c(0.25, 0.1)   # margen lateral para etiquetas externas
    ) +
    scale_fill_manual(values = colores_estado, name = "Metabolic status",
                      breaks = c("MH", "MUH")) +
    scale_y_continuous(breaks = seq(0, 100, by = 20),
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, 100), clip = "off") +
    facet_wrap(~ Panel_label, strip.position = "bottom") +
    labs(
      x   = NULL,
      y   = if (mostrar_eje_y) "Participants (%)" else NULL,
      tag = etiqueta_panel
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x        = element_text(size = 12, face = "bold", color = "gray20"),
      axis.text.y        = if (mostrar_eje_y) element_text(size = 10, color = "gray20") else element_blank(),
      axis.title.y       = if (mostrar_eje_y) element_text(size = 12, angle = 90, margin = margin(r = 8)) else element_blank(),
      axis.ticks.y       = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3),
      plot.tag           = element_text(size = 14, face = "bold", color = "gray15"),
      plot.tag.position  = "topleft",
      strip.placement    = "outside",
      strip.text         = element_text(face = "bold", size = 15, color = "gray20",
                                        margin = margin(t = 7, b = 7)),
      strip.background   = element_rect(fill = "gray95", color = NA),
      plot.background    = element_rect(fill = "white", color = NA),
      panel.background   = element_rect(fill = "white", color = NA),
      plot.margin        = margin(t = margen_superior, r = 10, b = 8, l = 10)
    )
}

# -- Construccion de los paneles ----------------------------------------------

paneles <- lapply(seq_along(orden_paneles), function(i) {
  nm <- orden_paneles[i]
  hacer_alluvial(
    cel              = celdas[[nm]],
    etiqueta_estrato = nm,
    etiqueta_panel   = etiquetas_paneles[i],
    mostrar_eje_y    = (i == 1)
  )
})
names(paneles) <- orden_paneles

# -- Ensamblado: 4 paneles en una fila, leyenda unica al pie ------------------

figura_1 <- wrap_plots(paneles, nrow = 1) +
  plot_layout(guides = "collect") &
  theme(
    legend.position    = "bottom",
    legend.title       = element_text(face = "bold", size = 14),
    legend.text        = element_text(size = 12),
    legend.key.size    = grid::unit(1.6, "lines"),
    legend.key.spacing = grid::unit(0.6, "lines"),   # ggplot2 >= 3.5.0
    legend.margin      = margin(t = 6, b = 4)
  )

# suppressWarnings: mismo aviso esperado de ggalluvial al dibujar
suppressWarnings(print(figura_1))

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

guardar_figura(figura_1, "Figure_1", ancho = 15.8, alto = 7.6)

# ==============================================================================
# TABLAS (mismos numeros que la figura; solo se imprimen)
# ==============================================================================

fmt_np <- function(n, N) paste0(formatC(n, format = "d", big.mark = ","),
                                " (", formatC(100 * n / N, format = "f", digits = 1), "%)")

# Tabla A. Prevalencia de MH/MUH por definicion y estrato
tabla_prevalencia <- bind_rows(lapply(orden_paneles, function(nm) {
  cel <- celdas[[nm]]; N <- cel$N[1]
  tibble(
    Stratum = nm,
    N       = N,
    A_MH    = fmt_np(sum(cel$n[cel$A == "MH"]),  N),
    A_MUH   = fmt_np(sum(cel$n[cel$A == "MUH"]), N),
    B_MH    = fmt_np(sum(cel$n[cel$B == "MH"]),  N),
    B_MUH   = fmt_np(sum(cel$n[cel$B == "MUH"]), N)
  )
}))

# Tabla B. Concordancia y discordancia A vs B
tabla_flujo <- bind_rows(lapply(orden_paneles, function(nm) {
  cel <- celdas[[nm]]; N <- cel$N[1]
  g <- function(a, b) cel$n[cel$A == a & cel$B == b]
  tibble(
    Stratum          = nm,
    N                = N,
    Both_MH          = fmt_np(g("MH",  "MH"),  N),
    A_MH_to_B_MUH    = fmt_np(g("MH",  "MUH"), N),
    A_MUH_to_B_MH    = fmt_np(g("MUH", "MH"),  N),
    Both_MUH         = fmt_np(g("MUH", "MUH"), N),
    Discordant_total = fmt_np(g("MH", "MUH") + g("MUH", "MH"), N),
    Concordant_total = fmt_np(g("MH", "MH")  + g("MUH", "MUH"), N)
  )
}))

cat("\n=== Tabla A. Prevalencia de MH/MUH por definicion y categoria de IMC ===\n")
print(as.data.frame(tabla_prevalencia), row.names = FALSE)

cat("\n=== Tabla B. Concordancia/discordancia Definition A vs Definition B ===\n")
print(as.data.frame(tabla_flujo), row.names = FALSE)

# ==============================================================================
# ACUERDO ENTRE DEFINICIONES: %, KAPPA DE COHEN Y McNEMAR
# ==============================================================================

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

# Kappa de Cohen; IC 95% con la varianza asintotica de Fleiss, Cohen y Everitt.
kappa_cohen <- function(tab) {
  n  <- sum(tab)
  p  <- tab / n
  pr <- rowSums(p)
  pc <- colSums(p)
  po <- sum(diag(p))
  pe <- sum(pr * pc)
  k  <- (po - pe) / (1 - pe)
  m  <- nrow(tab)
  t1 <- 0
  for (i in seq_len(m)) t1 <- t1 + p[i, i] * (1 - (pr[i] + pc[i]) * (1 - k))^2
  t2 <- 0
  for (i in seq_len(m)) for (j in seq_len(m)) {
    if (i != j) t2 <- t2 + p[i, j] * (pc[i] + pr[j])^2
  }
  t2 <- t2 * (1 - k)^2
  t3 <- (k - pe * (1 - k))^2
  se <- sqrt((t1 + t2 - t3) / (n * (1 - pe)^2))
  list(kappa = k, lo = k - 1.96 * se, hi = k + 1.96 * se, po = po)
}

tabla_acuerdo <- bind_rows(lapply(orden_paneles, function(nm) {
  cel <- celdas[[nm]]; N <- cel$N[1]
  g   <- function(a, b) cel$n[cel$A == a & cel$B == b]
  tab <- matrix(c(g("MH", "MH"),  g("MH", "MUH"),
                  g("MUH", "MH"), g("MUH", "MUH")),
                nrow = 2, byrow = TRUE,
                dimnames = list(A = c("MH", "MUH"), B = c("MH", "MUH")))
  kp <- kappa_cohen(tab)
  mc <- mcnemar.test(tab, correct = TRUE)
  tibble(
    Stratum          = nm,
    N                = N,
    Agreement        = fmt_np(tab["MH", "MH"] + tab["MUH", "MUH"], N),
    `Kappa (95% CI)` = sprintf("%.2f (%.2f-%.2f)", kp$kappa, kp$lo, kp$hi),
    `McNemar chi2`   = formatC(unname(mc$statistic), format = "f", digits = 1),
    `McNemar P`      = fmt_p(mc$p.value)
  )
}))

cat("\n=== Tabla C. Acuerdo, kappa de Cohen y McNemar (Definition A vs B) ===\n")
print(as.data.frame(tabla_acuerdo), row.names = FALSE)
