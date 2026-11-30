###############################################################################
# eFigure 2. Combinations of Abnormal Components Under the 2 Metabolic
#            Health Definitions
#
# Code for: Metabolic Health Definitions and Cardiometabolic Risk
# Stratification in Mexican Adults of the oriGen Project.
#
# UpSet-type plots of combinations of abnormal components:
#   A: Definition A (5 components)
#   B: Definition B (3 components)
# Abnormal component = metabolic health criterion met. Percentages over the
# analytic sample.
# Console: prevalence of each component (overall, by BMI category and sex),
# number of abnormal components per participant, and combinations.
#
# Definition A: harmonized metabolic syndrome criteria with Latin American
#               waist circumference cutoffs; MUH = 2 or more of 5 components
# Definition B: empirically derived definition (Zembic et al);
#               MUH = 1 or more of 3 components
#
# Analytic population: BMI >=18.5 kg/m2, sex recorded as female or male, and
# metabolic health status classifiable under both definitions.
# Output is printed to the console and graphics device; no files are written.
# Text sizes are absolute (points). The submitted figure was exported from
# RStudio (Export > Save as PDF, cairo_pdf device) at 10 x 7.5 in.
###############################################################################

pkgs <- c("dplyr", "readr", "stringr", "tidyr", "tibble", "ggplot2", "patchwork")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
invisible(lapply(pkgs, library, character.only = TRUE))

options(width = 250, dplyr.summarise.inform = FALSE)

data_path <- "path/to/questionnaire_data.tsv"   # oriGen questionnaire file (tab-separated)
base      <- read_tsv(data_path, show_col_types = FALSE)

# Figure options
INCLUIR_CERO   <- FALSE     # TRUE = adds a bar for participants with no abnormal component
COLOR_BARRA    <- "#9E9AC8"
COLOR_PUNTO_SI <- "gray10"
COLOR_PUNTO_NO <- "gray85"

# == Helper functions ==========================================================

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

titulo <- function(txt) cat("\n\n", strrep("=", 100), "\n", txt, "\n", strrep("=", 100), "\n", sep = "")
imprimir <- function(df) print(as.data.frame(df), row.names = FALSE, right = FALSE)

fmt_n <- function(n) formatC(n, format = "d", big.mark = ",")

fmt_np <- function(x) {
  tot <- sum(!is.na(x))
  if (tot == 0) return(NA_character_)
  n <- sum(x == 1L, na.rm = TRUE)
  sprintf("%s (%.1f)", fmt_n(n), 100 * n / tot)
}

fmt_np_nivel <- function(x, nivel) {
  tot <- sum(!is.na(x))
  if (tot == 0) return(NA_character_)
  n <- sum(x == nivel, na.rm = TRUE)
  sprintf("%s (%.1f)", fmt_n(n), 100 * n / tot)
}

fmt_p_jama <- function(p) {
  vapply(p, function(v) {
    if (is.na(v)) return(NA_character_)
    if (v < 0.001) return("<.001")
    if (v > 0.99)  return(">.99")
    s <- if (v < 0.01) sprintf("%.3f", v) else sprintf("%.2f", v)
    if (s == "0.05") s <- sprintf("%.3f", v)
    sub("^0", "", s)
  }, character(1))
}

p_chi_grp <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  tt <- table(as.character(x[ok]), as.character(g[ok]))
  if (nrow(tt) < 2 || ncol(tt) < 2) return(NA_real_)
  suppressWarnings(tryCatch(chisq.test(tt)$p.value, error = function(e) NA_real_))
}

# == Data preparation =========================================================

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

    diabetes            = safe_bool(HISTORIA_MEDICA.DIABETES),
    diabetes_tipo1      = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO1),
    diabetes_tipo2      = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO2),
    pastillas_glucosa   = safe_bool(HISTORIA_MEDICA.PASTILL_CONTROL_AZUCAR),
    insulina_glucosa    = safe_bool(HISTORIA_MEDICA.INSULINA_CONTROL_AZUCAR),
    tratamiento_azucar  = safe_bool(HISTORIA_MEDICA.TRATAMIENTO_AZUCAR),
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

    # -- Definition B (empirically derived) -----------------------------------
    defB_diabetes = case_when(diabetes == 1L ~ 1L, diabetes == 0L ~ 0L, TRUE ~ NA_integer_),
    defB_presion = case_when(
      (!is.na(TAS) & TAS >= 130) | medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(medicamento_presion)              ~ 0L,
      TRUE ~ NA_integer_
    ),
    defB_icc = case_when(
      Sexo == "Female" & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      Sexo == "Female" & !is.na(ICC) & ICC < 0.95  ~ 0L,
      Sexo == "Male"   & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      Sexo == "Male"   & !is.na(ICC) & ICC < 1.03  ~ 0L,
      TRUE ~ NA_integer_
    ),
    defB_validos = rowSums(!is.na(cbind(defB_diabetes, defB_presion, defB_icc))),
    defB_n  = if_else(defB_validos == 3L, defB_diabetes + defB_presion + defB_icc, NA_integer_),
    defB_mh = case_when(!is.na(defB_n) & defB_n == 0L ~ "MH",
                        !is.na(defB_n) & defB_n >= 1L ~ "MUH",
                        TRUE ~ NA_character_),

    # -- Definition A (conventional) -----------------------------------------
    defA_cintura = case_when(
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA < 90  ~ 0L,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA < 80  ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_tg = case_when(
      (!is.na(TG) & TG >= 150) | med_lipidos_bin == 1L ~ 1L,
      !is.na(TG) | !is.na(med_lipidos_bin)             ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_hdl = case_when(
      (Sexo == "Male"   & !is.na(HDL) & HDL < 40) |
        (Sexo == "Female" & !is.na(HDL) & HDL < 50) |
        med_lipidos_bin == 1L ~ 1L,
      !is.na(HDL) | !is.na(med_lipidos_bin) ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_presion = case_when(
      (!is.na(TAS) & TAS >= 130) | (!is.na(TAD) & TAD >= 85) |
        medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(TAD) | !is.na(medicamento_presion) ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_glucosa = case_when(
      (!is.na(GLUCOSA) & GLUCOSA >= 100) |
        diabetes == 1L | diabetes_tipo1 == 1L | diabetes_tipo2 == 1L |
        pastillas_glucosa == 1L | insulina_glucosa == 1L |
        tratamiento_azucar == 1L ~ 1L,
      !is.na(GLUCOSA) | !is.na(diabetes) | !is.na(diabetes_tipo1) |
        !is.na(diabetes_tipo2) | !is.na(pastillas_glucosa) |
        !is.na(insulina_glucosa) | !is.na(tratamiento_azucar) ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_validos = rowSums(!is.na(cbind(defA_cintura, defA_tg, defA_hdl,
                                        defA_presion, defA_glucosa))),
    defA_n  = if_else(defA_validos == 5L,
                      defA_cintura + defA_tg + defA_hdl + defA_presion + defA_glucosa,
                      NA_integer_),
    defA_mh = case_when(!is.na(defA_n) & defA_n <= 1L ~ "MH",
                        !is.na(defA_n) & defA_n >= 2L ~ "MUH",
                        TRUE ~ NA_character_)
  ) %>%
  filter(!is.na(IMC), IMC >= 18.5, !is.na(Sexo), !is.na(defA_mh), !is.na(defB_mh)) %>%
  mutate(ESTADO_PESO = factor(ESTADO_PESO, levels = c("Normal weight", "Overweight", "Obesity")))

N_final <- nrow(datos)

titulo("SAMPLE SIZE CHECK")
imprimir(tibble(
  Group = c("Total", "MH, Definition A", "MUH, Definition A", "MH, Definition B", "MUH, Definition B"),
  No.   = fmt_n(c(N_final, sum(datos$defA_mh == "MH"), sum(datos$defA_mh == "MUH"),
                  sum(datos$defB_mh == "MH"), sum(datos$defB_mh == "MUH")))
))

comps_A <- c(
  defA_cintura = "Elevated waist circumference",
  defA_tg      = "Elevated triglycerides",
  defA_hdl     = "Low HDL cholesterol",
  defA_presion = "Elevated blood pressure",
  defA_glucosa = "Elevated glucose or diabetes"
)
comps_B <- c(
  defB_icc      = "Elevated waist-to-hip ratio",
  defB_presion  = "Elevated systolic blood pressure",
  defB_diabetes = "Diabetes"
)

# == Supporting tables ========================================================

idx_nw <- datos$ESTADO_PESO == "Normal weight"
idx_ow <- datos$ESTADO_PESO == "Overweight"
idx_ob <- datos$ESTADO_PESO == "Obesity"
idx_m  <- datos$Sexo == "Male"
idx_f  <- datos$Sexo == "Female"

encabezados <- c(
  "Component",
  paste0("Overall (N = ",       fmt_n(N_final),     ")"),
  paste0("Normal weight (n = ", fmt_n(sum(idx_nw)), ")"),
  paste0("Overweight (n = ",    fmt_n(sum(idx_ow)), ")"),
  paste0("Obesity (n = ",       fmt_n(sum(idx_ob)), ")"),
  "P value (BMI)",
  paste0("Female (n = ",        fmt_n(sum(idx_f)),  ")"),
  paste0("Male (n = ",          fmt_n(sum(idx_m)),  ")"),
  "P value (sex)"
)

fila_cab <- function(txt) tibble(Component = txt, Overall = "", NW = "", OW = "", OB = "",
                                 P_bmi = "", Women = "", Men = "", P_sex = "")

tabla_componentes <- function(comps, def_label) {
  bind_rows(fila_cab(def_label), bind_rows(lapply(names(comps), function(v) {
    x <- datos[[v]]
    tibble(Component = paste0("  ", comps[[v]]),
           Overall = fmt_np(x),
           NW = fmt_np(x[idx_nw]), OW = fmt_np(x[idx_ow]), OB = fmt_np(x[idx_ob]),
           P_bmi = fmt_p_jama(p_chi_grp(x, datos$ESTADO_PESO)),
           Women = fmt_np(x[idx_f]), Men = fmt_np(x[idx_m]),
           P_sex = fmt_p_jama(p_chi_grp(x, datos$Sexo)))
  })))
}

tabla_numero <- function(var_n, max_n, def_label) {
  x <- datos[[var_n]]
  bind_rows(fila_cab(def_label), bind_rows(lapply(0:max_n, function(k) {
    tibble(Component = paste0("  ", k, if (k == 1) " abnormal component" else " abnormal components"),
           Overall = fmt_np_nivel(x, k),
           NW = fmt_np_nivel(x[idx_nw], k), OW = fmt_np_nivel(x[idx_ow], k),
           OB = fmt_np_nivel(x[idx_ob], k),
           P_bmi = if (k == 0) fmt_p_jama(p_chi_grp(x, datos$ESTADO_PESO)) else "",
           Women = fmt_np_nivel(x[idx_f], k), Men = fmt_np_nivel(x[idx_m], k),
           P_sex = if (k == 0) fmt_p_jama(p_chi_grp(x, datos$Sexo)) else "")
  })))
}

titulo("ABNORMAL COMPONENTS, No. (%)")
t1 <- bind_rows(tabla_componentes(comps_A, "Definition A"),
                tabla_componentes(comps_B, "Definition B"))
names(t1) <- encabezados
imprimir(t1)

titulo("NUMBER OF ABNORMAL COMPONENTS PER PARTICIPANT, No. (%)")
cat("Definition A: MH = 0-1 abnormal components. Definition B: MH = 0.\n")
cat("P for the full distribution (one per definition).\n")
t2 <- bind_rows(tabla_numero("defA_n", 5, "Definition A"),
                tabla_numero("defB_n", 3, "Definition B"))
names(t2) <- encabezados
imprimir(t2)

combinaciones <- function(comps) {
  m <- as.data.frame(datos[, names(comps)])
  out <- tibble(clave = do.call(paste0, m)) %>%
    count(clave, name = "n") %>%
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

for (def in c("A", "B")) {
  cb <- if (def == "A") comb_A else comb_B
  titulo(paste0("COMBINATIONS OF ABNORMAL COMPONENTS - DEFINITION ", def))
  imprimir(cb %>% transmute(Rank = row_number(), Combination,
                            `No. of components` = n_comp,
                            `No. (%)` = sprintf("%s (%.1f)", fmt_n(n), pct)))
}

# == eFigure 2 (UpSet) =========================================================

# vertical = TRUE: bar labels show % only, rotated 90 degrees (panel with
# many combinations); FALSE: No. and % shown horizontally
hacer_upset <- function(comb, comps, vertical = FALSE) {
  df <- comb
  if (!INCLUIR_CERO) df <- df %>% filter(n_comp > 0)
  df <- df %>% arrange(desc(n)) %>% mutate(x = row_number())
  lims_x <- c(0.5, nrow(df) + 0.5)

  # Bars: frequency of each combination
  p_bar <- ggplot(df, aes(x = x, y = pct)) +
    geom_col(fill = COLOR_BARRA, color = "gray30", linewidth = 0.25, width = 0.7) +
    {if (vertical)
      geom_text(aes(label = sprintf("%.1f%%", pct)), angle = 90, hjust = -0.15,
                vjust = 0.5, size = 3.2, color = "gray20")
     else
      geom_text(aes(label = paste0(fmt_n(n), "\n", sprintf("%.1f%%", pct))),
                vjust = -0.25, size = 3.5, lineheight = 0.85, color = "gray20")} +
    scale_x_continuous(limits = lims_x, expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, if (vertical) 0.30 else 0.22))) +
    labs(x = NULL, y = "Participants, %") +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(),
          axis.text.y  = element_text(size = 10),
          axis.title.y = element_text(size = 11, margin = margin(r = 6)),
          plot.margin = margin(5, 5, 0, 5))

  # Dot matrix: components present in each combination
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

  # Side bars: % with each abnormal component
  tam <- tibble(
    Component = factor(unname(comps), levels = niveles_y),
    pct = vapply(names(comps), function(v) 100 * sum(datos[[v]] == 1L) / N_final, numeric(1))
  )
  p_tam <- ggplot(tam, aes(x = pct, y = Component)) +
    geom_col(fill = "gray55", width = 0.6) +
    geom_text(aes(label = sprintf("%.1f%%", pct)), hjust = 1.1, size = 3.2, color = "gray20") +
    scale_x_reverse(expand = expansion(mult = c(0.35, 0))) +
    scale_y_discrete(drop = FALSE) +
    labs(x = "Participants with\nabnormal component, %", y = NULL) +
    theme_minimal(base_size = 9) +
    theme(axis.text.y = element_blank(), panel.grid = element_blank(),
          axis.title.x = element_text(size = 10), axis.text.x = element_text(size = 9),
          plot.margin = margin(0, 0, 5, 5))

  plot_spacer() + p_bar + p_tam + p_mat +
    plot_layout(design = "AB\nCD", widths = c(1.1, 5),
                heights = c(2.2, 0.28 * length(comps) + 0.2))
}

etiqueta_panel <- function(p, tag) {
  wrap_elements(full = p) +
    labs(tag = tag) +
    theme(plot.tag = element_text(size = 14, face = "bold"),
          plot.tag.position = c(0.005, 0.985))
}

efigura_2 <- etiqueta_panel(hacer_upset(comb_A, comps_A, vertical = TRUE), "A") /
  etiqueta_panel(hacer_upset(comb_B, comps_B), "B") +
  plot_layout(heights = c(1.15, 1))

print(efigura_2)
