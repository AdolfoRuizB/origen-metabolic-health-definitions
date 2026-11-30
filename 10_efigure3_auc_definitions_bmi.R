###############################################################################
# eFigure 3. Discrimination of Cardiometabolic Outcomes by Metabolic Health
#            Definitions Across BMI Categories
#
# Code for: Metabolic Health Definitions and Cardiometabolic Risk
# Stratification in Mexican Adults of the oriGen Project.
#
# AUC (95% CI, DeLong) of the MH/MUH classification under Definition A and
# Definition B for CVD, FLD, and CKD, in the total population and by BMI
# category.
# Console: paired DeLong comparison of AUCs between definitions.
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
# RStudio (Export > Save as PDF, cairo_pdf device) at 10 x 6 in.
###############################################################################

library(dplyr)
library(readr)
library(stringr)
library(pROC)
library(ggplot2)

options(width = 200)

data_path <- "path/to/questionnaire_data.tsv"   # oriGen questionnaire file (tab-separated)
base      <- read_tsv(data_path, show_col_types = FALSE)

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

# == Data preparation =========================================================

datos <- base %>%
  transmute(
    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    SEXO = case_when(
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
    med_lipidos_bin     = safe_bool(HISTORIA_MEDICA.TRATA_MEDICAMENTO),

    cvd_1 = safe_bool(HISTORIA_MEDICA.INFARTO_AGUDO_MIOCARDIO),
    cvd_2 = safe_bool(HISTORIA_MEDICA.INFARTO_CEREBRAL),
    cvd_3 = safe_bool(HISTORIA_MEDICA.ENF_CORONARIA_ISQ),
    cvd_4 = safe_bool(HISTORIA_MEDICA.ENF_ARTERIAL_PERIF),
    cvd_5 = safe_bool(HISTORIA_MEDICA.ATEROESCLEROSIS),
    cvd_6 = safe_bool(HISTORIA_MEDICA.INSUFICIENCIA_CARDIACA),
    higado_raw = safe_bool(HISTORIA_MEDICA.HIGADO_GRASO),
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
    TAD         = clip_rango(TAD,         40,  160)
  ) %>%
  mutate(
    GLUCOSA = if_else(!is.na(AYUNO_HORAS) & AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),

    # Outcomes: 1 if any item is positive; 0 if none is positive and at least
    # one is evaluable; NA if all items are missing
    CVD = case_when(
      cvd_1 == 1L | cvd_2 == 1L | cvd_3 == 1L |
        cvd_4 == 1L | cvd_5 == 1L | cvd_6 == 1L ~ 1L,
      !is.na(cvd_1) | !is.na(cvd_2) | !is.na(cvd_3) |
        !is.na(cvd_4) | !is.na(cvd_5) | !is.na(cvd_6) ~ 0L,
      TRUE ~ NA_integer_
    ),
    FLD = case_when(
      higado_raw == 1L ~ 1L,
      higado_raw == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),
    CKD = case_when(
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

    # -- Definition B (empirically derived) -----------------------------------
    defB_diabetes = case_when(diabetes == 1L ~ 1L, diabetes == 0L ~ 0L, TRUE ~ NA_integer_),
    defB_presion = case_when(
      (!is.na(TAS) & TAS >= 130) | medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(medicamento_presion)              ~ 0L,
      TRUE ~ NA_integer_
    ),
    defB_icc = case_when(
      SEXO == "Female" & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      SEXO == "Female" & !is.na(ICC) & ICC < 0.95  ~ 0L,
      SEXO == "Male"   & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      SEXO == "Male"   & !is.na(ICC) & ICC < 1.03  ~ 0L,
      TRUE ~ NA_integer_
    ),
    defB_validos = rowSums(!is.na(cbind(defB_diabetes, defB_presion, defB_icc))),
    defB_n   = if_else(defB_validos == 3L, defB_diabetes + defB_presion + defB_icc, NA_integer_),
    defB_bin = case_when(!is.na(defB_n) & defB_n == 0L ~ 0L,
                         !is.na(defB_n) & defB_n >= 1L ~ 1L,
                         TRUE ~ NA_integer_),

    # -- Definition A (conventional) -----------------------------------------
    defA_cintura = case_when(
      SEXO == "Male"   & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      SEXO == "Male"   & !is.na(CINTURA) & CINTURA < 90  ~ 0L,
      SEXO == "Female" & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      SEXO == "Female" & !is.na(CINTURA) & CINTURA < 80  ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_tg = case_when(
      (!is.na(TG) & TG >= 150) | med_lipidos_bin == 1L ~ 1L,
      !is.na(TG) | !is.na(med_lipidos_bin)             ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_hdl = case_when(
      (SEXO == "Male"   & !is.na(HDL) & HDL < 40) |
        (SEXO == "Female" & !is.na(HDL) & HDL < 50) |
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
    defA_n   = if_else(defA_validos == 5L,
                       defA_cintura + defA_tg + defA_hdl + defA_presion + defA_glucosa,
                       NA_integer_),
    defA_bin = case_when(!is.na(defA_n) & defA_n <= 1L ~ 0L,
                         !is.na(defA_n) & defA_n >= 2L ~ 1L,
                         TRUE ~ NA_integer_)
  ) %>%
  filter(!is.na(ESTADO_PESO), !is.na(SEXO), !is.na(defA_bin), !is.na(defB_bin))

cat("Analytic sample, N:", format(nrow(datos), big.mark = ","), "\n")

# == Strata, outcomes, and definitions =========================================

niveles_estrato <- c("Total", "Normal weight", "Overweight", "Obesity")

estratos_list <- list(
  list(label = "Total",         df = datos),
  list(label = "Normal weight", df = datos %>% filter(ESTADO_PESO == "Normal weight")),
  list(label = "Overweight",    df = datos %>% filter(ESTADO_PESO == "Overweight")),
  list(label = "Obesity",       df = datos %>% filter(ESTADO_PESO == "Obesity"))
)

outcomes_list <- c("CVD", "FLD", "CKD")

definiciones_list <- list(
  list(var = "defA_bin", label = "A"),
  list(var = "defB_bin", label = "B")
)

# == AUC + 95% CI (DeLong) ====================================================

calc_auc_ic <- function(df, outcome_var, def_var, def_label, estrato_label) {
  d <- df %>%
    filter(!is.na(.data[[outcome_var]]), !is.na(.data[[def_var]])) %>%
    mutate(Y = as.integer(.data[[outcome_var]]), X = as.integer(.data[[def_var]]))
  if (n_distinct(d$Y) < 2 | n_distinct(d$X) < 2 | nrow(d) < 20) return(NULL)
  roc_obj <- tryCatch(roc(d$Y, d$X, quiet = TRUE), error = function(e) NULL)
  if (is.null(roc_obj)) return(NULL)
  ci_vals <- tryCatch(ci.auc(roc_obj, method = "delong"), error = function(e) NULL)
  if (is.null(ci_vals)) return(NULL)
  tibble(Stratum = estrato_label, Outcome = outcome_var, Definition = def_label,
         AUC = round(as.numeric(auc(roc_obj)), 3),
         CI_low = round(ci_vals[1], 3), CI_high = round(ci_vals[3], 3))
}

tabla_aucs <- bind_rows(lapply(estratos_list, function(est) {
  bind_rows(lapply(outcomes_list, function(ov) {
    bind_rows(lapply(definiciones_list, function(def) {
      calc_auc_ic(est$df, ov, def$var, def$label, est$label)
    }))
  }))
})) %>%
  mutate(Stratum    = factor(Stratum, levels = niveles_estrato),
         Outcome    = factor(Outcome, levels = outcomes_list),
         Definition = factor(Definition, levels = c("A", "B")))

# == Paired DeLong comparison: Definition A vs Definition B ====================

comparar_auc <- function(df, outcome_var, estrato_label) {
  d <- df %>%
    filter(!is.na(.data[[outcome_var]])) %>%
    mutate(Y = as.integer(.data[[outcome_var]]))
  if (n_distinct(d$Y) < 2 || nrow(d) < 20) return(NULL)
  roc_a <- tryCatch(roc(d$Y, as.numeric(d$defA_bin), quiet = TRUE), error = function(e) NULL)
  roc_b <- tryCatch(roc(d$Y, as.numeric(d$defB_bin), quiet = TRUE), error = function(e) NULL)
  if (is.null(roc_a) || is.null(roc_b)) return(NULL)
  ci_a <- as.numeric(ci.auc(roc_a, method = "delong"))
  ci_b <- as.numeric(ci.auc(roc_b, method = "delong"))
  prueba <- tryCatch(roc.test(roc_a, roc_b, method = "delong", paired = TRUE),
                     error = function(e) NULL)
  tibble(
    Stratum = estrato_label, Outcome = outcome_var,
    N = nrow(d), Events = sum(d$Y == 1L),
    `AUC, Definition A (95% CI)` = sprintf("%.3f (%.3f-%.3f)", ci_a[2], ci_a[1], ci_a[3]),
    `AUC, Definition B (95% CI)` = sprintf("%.3f (%.3f-%.3f)", ci_b[2], ci_b[1], ci_b[3]),
    `Difference (B - A)` = round(ci_b[2] - ci_a[2], 3),
    `DeLong P` = if (is.null(prueba)) NA_character_ else fmt_p_jama(prueba$p.value)
  )
}

tabla_comparacion <- bind_rows(lapply(estratos_list, function(est) {
  bind_rows(lapply(outcomes_list, function(ov) comparar_auc(est$df, ov, est$label)))
}))

cat("\n=== AUC by definition and paired DeLong comparison (Definition A vs B) ===\n")
print(as.data.frame(tabla_comparacion), row.names = FALSE)

# == eFigure 3 =================================================================

str_offset  <- c("Total" = 0.30, "Normal weight" = 0.10, "Overweight" = -0.10, "Obesity" = -0.30)
colores_str <- c("Total" = "black", "Normal weight" = "#2171B5",
                 "Overweight" = "#238B45", "Obesity" = "#CB181D")
formas_str  <- c("Total" = 18, "Normal weight" = 16, "Overweight" = 17, "Obesity" = 15)
tamanos_str <- c("Total" = 5.6, "Normal weight" = 4.0, "Overweight" = 4.0, "Obesity" = 4.0)

df_plot <- tabla_aucs %>%
  mutate(y_base = if_else(Definition == "A", 2, 1),
         y_pos  = y_base + str_offset[as.character(Stratum)])

y_def_labels <- df_plot %>%
  group_by(Definition) %>%
  summarise(y_mid = mean(y_pos), .groups = "drop")

efigura_3 <- ggplot(df_plot, aes(x = AUC, y = y_pos, color = Stratum, shape = Stratum)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray60", linewidth = 0.64) +
  geom_hline(yintercept = 1.5, color = "gray80", linewidth = 0.64) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), orientation = "y",
                width = 0.10, linewidth = 0.96) +
  geom_point(aes(size = Stratum)) +
  facet_wrap(~ Outcome, nrow = 1, scales = "free_x") +
  scale_color_manual(values = colores_str, name = "BMI category") +
  scale_shape_manual(values = formas_str, name = "BMI category") +
  scale_size_manual(values = tamanos_str, guide = "none") +
  guides(color = guide_legend(override.aes = list(size = 5, linewidth = 1.2)),
         shape = guide_legend()) +
  scale_x_continuous(breaks = seq(0.45, 0.80, by = 0.05),
                     labels = function(x) sprintf("%.2f", x)) +
  scale_y_continuous(breaks = y_def_labels$y_mid,
                     labels = paste("Definition", y_def_labels$Definition),
                     limits = c(0.5, 2.7)) +
  labs(x = "AUC (95% CI)", y = NULL) +
  theme_minimal(base_size = 18) +
  theme(
    strip.text         = element_text(face = "bold", size = 13, color = "gray20"),
    strip.background   = element_rect(fill = "gray95", color = NA),
    axis.text.x        = element_text(size = 13, color = "gray20", angle = 30, hjust = 1),
    axis.text.y        = element_text(size = 13, color = "gray20", face = "bold"),
    axis.title.x       = element_text(size = 14, margin = margin(t = 6)),
    legend.title       = element_text(face = "bold", size = 12),
    legend.text        = element_text(size = 11),
    legend.position    = "bottom",
    legend.key.size    = grid::unit(1.1, "cm"),
    panel.grid.major.x = element_line(color = "gray92", linewidth = 0.3),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    plot.margin        = margin(24, 32, 24, 32)
  )

print(efigura_3)
