###############################################################################
# Figure 3. Discrimination of Cardiometabolic Outcomes by Cardiometabolic
#           Indices Across BMI Categories
#
# Code for: Metabolic Health Definitions and Cardiometabolic Risk
# Stratification in Mexican Adults of the oriGen Project.
#
# AUC (95% CI, DeLong) of 27 cardiometabolic indices (biochemical,
# anthropometric, and composite) for CVD, FLD, and CKD, in the total
# population and by BMI category.
# Console: AUC by index and BMI category; top 6 indices per outcome.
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
# RStudio (Export > Save as PDF, cairo_pdf device) at 12.3 x 9.2 in.
###############################################################################

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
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

# == Data preparation =========================================================

datos <- base %>%
  transmute(
    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    SEXO = case_when(
      SEXO_RAW %in% c("H", "HOMBRE", "MASCULINO", "MALE", "MAN")        ~ "Male",
      SEXO_RAW %in% c("M", "MUJER", "F", "FEMENINO", "FEMALE", "WOMAN") ~ "Female",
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
    AYUNO_HORAS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSA   = if_else(AYUNO_HORAS >= 8,
                        suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)), NA_real_),
    BFM       = suppressWarnings(as.numeric(INBODY.BFM_Body_Fat_Mass)),
    SMM       = suppressWarnings(as.numeric(INBODY.SMM_Skeletal_Muscle_Mass)),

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
    higado_raw = safe_bool(HISTORIA_MEDICA.HIGADO_GRASO),
    renal_1    = safe_bool(HISTORIA_MEDICA.ENFERMEDAD_RENAL_CRONICA),
    renal_2    = safe_bool(HISTORIA_MEDICA.INSUFICIENCIA_RENAL),
    renal_3    = safe_bool(HISTORIA_MEDICA.DIALISIS_POR_RENAL),
    renal_4    = safe_bool(HISTORIA_MEDICA.HEMODIALISIS)
  ) %>%
  # Cleaning of raw variables before calculating the indices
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
    defB_diabetes = case_when(
      diabetes == 1L ~ 1L,
      diabetes == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),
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
    defB_n = if_else(defB_validos == 3L,
                     defB_diabetes + defB_presion + defB_icc, NA_integer_),
    defB_bin = case_when(
      !is.na(defB_n) & defB_n == 0L ~ 0L,
      !is.na(defB_n) & defB_n >= 1L ~ 1L,
      TRUE ~ NA_integer_
    ),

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
    defA_n = if_else(defA_validos == 5L,
                     defA_cintura + defA_tg + defA_hdl + defA_presion + defA_glucosa,
                     NA_integer_),
    defA_bin = case_when(
      !is.na(defA_n) & defA_n <= 1L ~ 0L,
      !is.na(defA_n) & defA_n >= 2L ~ 1L,
      TRUE ~ NA_integer_
    ),

    # -- Cardiometabolic indices (formulas in eTable 1) -----------------------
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
                              1 - ((CINTURA / (2 * pi))^2 / ((TALLA_CM / 2)^2)))),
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
    GRASA_MUSCULO = if_else(!is.na(BFM) & !is.na(SMM) & SMM > 0, BFM / SMM, NA_real_),
    WWI           = if_else(!is.na(CINTURA) & !is.na(PESO) & PESO > 0,
                            CINTURA / sqrt(PESO), NA_real_),
    ABSI          = if_else(!is.na(IMC) & IMC > 0 & !is.na(TALLA_M) & TALLA_M > 0 & !is.na(CINTURA),
                            CINTURA / (IMC^(2/3) * TALLA_M^(1/2)), NA_real_),
    C_INDEX       = if_else(!is.na(PESO) & PESO > 0 & !is.na(TALLA_M) & TALLA_M > 0 & !is.na(CINTURA),
                            (CINTURA / 100) / (0.109 * sqrt(PESO / TALLA_M)), NA_real_),
    FFMI          = if_else(!is.na(PESO) & !is.na(BFM) & !is.na(TALLA_M) & TALLA_M > 0 & PESO > BFM,
                            (PESO - BFM) / TALLA_M^2, NA_real_),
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
    MCMI          = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 &
                              !is.na(HDL) & HDL > 0 & !is.na(ICE),
                            log((TG * GLUCOSA) / HDL) * ICE, NA_real_),
    METS_IR       = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 &
                              !is.na(HDL) & HDL > 0 & !is.na(IMC) & IMC > 0,
                            (log((2 * GLUCOSA) + TG) * IMC) / log(HDL), NA_real_)
  ) %>%
  filter(
    !is.na(ESTADO_PESO),
    !is.na(SEXO),
    !is.na(defA_bin),
    !is.na(defB_bin)
  )

cat("Analytic sample, N:", format(nrow(datos), big.mark = ","), "\n")

# == Indices, strata, and outcomes =============================================

indices_def <- tibble(
  var = c("TG_HDL", "CT_HDL", "LDL_HDL", "HDL_LDL", "NO_HDL", "AIP", "TyG", "LCI",
          "IMC", "ICE", "BRI", "RFM", "FMI", "SMI", "GRASA_MUSCULO", "WWI", "ABSI",
          "C_INDEX", "FFMI",
          "TyG_IMC", "TyG_CINTURA", "TyG_ICE", "CMI", "LAP", "VAI", "MCMI", "METS_IR"),
  label = c("TG/HDL ratio", "TC/HDL ratio", "LDL/HDL ratio", "HDL/LDL ratio",
            "Non-HDL cholesterol", "AIP", "TyG index", "LCI",
            "BMI", "WHtR", "BRI", "RFM", "FMI", "SMI", "Fat-to-muscle ratio", "WWI",
            "ABSI", "Conicity index", "FFMI",
            "TyG-BMI", "TyG-waist circumference", "TyG-WHtR",
            "CMI", "LAP", "VAI", "MCMI", "METS-IR"),
  seccion = c(rep("Biochemical", 8), rep("Anthropometric", 11), rep("Composite", 8))
)

niveles_estrato <- c("Total", "Normal weight", "Overweight", "Obesity")

estratos_list <- list(
  list(label = "Total",         df = datos),
  list(label = "Normal weight", df = datos %>% filter(ESTADO_PESO == "Normal weight")),
  list(label = "Overweight",    df = datos %>% filter(ESTADO_PESO == "Overweight")),
  list(label = "Obesity",       df = datos %>% filter(ESTADO_PESO == "Obesity"))
)

outcomes_list <- list(
  list(var = "CVD", label = "CVD"),
  list(var = "FLD", label = "FLD"),
  list(var = "CKD", label = "CKD")
)

# == AUC + 95% CI (DeLong) ====================================================

calc_auc_ic <- function(x_vec, y_vec) {
  df <- data.frame(x = x_vec, y = y_vec) %>% filter(!is.na(x), !is.na(y), is.finite(x))
  vacio <- tibble(AUC = NA_real_, CI_low = NA_real_, CI_high = NA_real_)
  if (n_distinct(df$y) < 2 | nrow(df) < 20) return(vacio)
  roc_obj <- tryCatch(roc(df$y, df$x, quiet = TRUE), error = function(e) NULL)
  if (is.null(roc_obj)) return(vacio)
  ci_vals <- tryCatch(ci.auc(roc_obj, method = "delong"), error = function(e) NULL)
  tibble(
    AUC     = round(as.numeric(auc(roc_obj)), 3),
    CI_low  = if (!is.null(ci_vals)) round(ci_vals[1], 3) else NA_real_,
    CI_high = if (!is.null(ci_vals)) round(ci_vals[3], 3) else NA_real_
  )
}

cat("Calculating AUCs...\n")

tabla_completa <- bind_rows(lapply(estratos_list, function(est) {
  bind_rows(lapply(outcomes_list, function(out) {
    bind_rows(lapply(seq_len(nrow(indices_def)), function(i) {
      res <- calc_auc_ic(est$df[[indices_def$var[i]]], est$df[[out$var]])
      tibble(Stratum = est$label, Outcome = out$label,
             var = indices_def$var[i], label = indices_def$label[i],
             AUC = res$AUC, CI_low = res$CI_low, CI_high = res$CI_high)
    }))
  }))
})) %>%
  mutate(Stratum = factor(Stratum, levels = niveles_estrato),
         Outcome = factor(Outcome, levels = c("CVD", "FLD", "CKD")))

# == Supporting tables ========================================================

fmt_auc <- function(a, lo, hi) ifelse(is.na(a), "-", sprintf("%.3f (%.3f-%.3f)", a, lo, hi))

tabla_fig <- tabla_completa %>%
  left_join(indices_def %>% select(var, seccion), by = "var") %>%
  mutate(AUC_txt = fmt_auc(AUC, CI_low, CI_high))

orden_secc <- c("Biochemical", "Anthropometric", "Composite")

for (oc in levels(tabla_fig$Outcome)) {
  wide <- tabla_fig %>%
    filter(Outcome == oc) %>%
    select(var, label, seccion, Stratum, AUC_txt) %>%
    pivot_wider(names_from = Stratum, values_from = AUC_txt) %>%
    left_join(tabla_fig %>% filter(Outcome == oc, Stratum == "Total") %>%
                select(var, AUC_tot = AUC), by = "var") %>%
    arrange(factor(seccion, levels = orden_secc), desc(AUC_tot)) %>%
    select(Section = seccion, Index = label, all_of(niveles_estrato))
  cat("\n=== AUC (95% CI) of the indices for", oc, "by BMI category ===\n")
  print(as.data.frame(wide), row.names = FALSE)
}

for (oc in levels(tabla_fig$Outcome)) {
  cat("\n=== Top 6 indices by AUC (Total) -", oc, "===\n")
  top <- tabla_fig %>%
    filter(Outcome == oc, Stratum == "Total", !is.na(AUC)) %>%
    arrange(desc(AUC)) %>% slice_head(n = 6) %>%
    select(Index = label, Section = seccion, AUC, CI_low, CI_high)
  print(as.data.frame(top), row.names = FALSE)
}

# == Figure ====================================================================

colores_str <- c("Total" = "black", "Normal weight" = "#2171B5",
                 "Overweight" = "#238B45", "Obesity" = "#CB181D")
formas_str  <- c("Total" = 18, "Normal weight" = 16, "Overweight" = 17, "Obesity" = 15)
tamanos_str <- c("Total" = 2.5, "Normal weight" = 1.8, "Overweight" = 1.8, "Obesity" = 1.8)
offset_str  <- c("Total" = 0.22, "Normal weight" = 0.07, "Overweight" = -0.07, "Obesity" = -0.22)

# Common x-axis range; coord_cartesian only clips the view
auc_lims   <- c(0.40, 0.80)
auc_breaks <- seq(auc_lims[1], auc_lims[2], by = 0.05)

# Vertical order: sections (Biochemical at the top) and, within each section,
# overall AUC for CVD from highest (top) to lowest
build_y_map <- function(df_total, gap = 1.5) {
  df_ordered <- df_total %>%
    left_join(indices_def %>% select(var, seccion), by = "var") %>%
    mutate(seccion = factor(seccion, levels = c("Composite", "Anthropometric", "Biochemical"))) %>%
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
  df_ordered %>% mutate(y_base = y_pos) %>% select(var, seccion, y_base)
}

y_map <- build_y_map(tabla_completa %>% filter(Stratum == "Total", Outcome == "CVD"))

sec_labels <- y_map %>%
  group_by(seccion) %>%
  summarise(y_sec = max(y_base) + 1.15, .groups = "drop") %>%
  mutate(Outcome = factor("CVD", levels = c("CVD", "FLD", "CKD")),
         label   = as.character(seccion))

sep_lines <- y_map %>%
  group_by(seccion) %>%
  summarise(y_max = max(y_base), .groups = "drop") %>%
  arrange(seccion) %>%
  filter(row_number() < n()) %>%
  mutate(y_sep = y_max + 1.45)

df_plot <- tabla_completa %>%
  left_join(y_map, by = "var") %>%
  mutate(y_pos     = y_base + offset_str[as.character(Stratum)],
         CI_low_p  = pmax(CI_low,  auc_lims[1]),
         CI_high_p = pmin(CI_high, auc_lims[2]))

y_labels <- df_plot %>%
  group_by(var, label) %>%
  summarise(y_mid = mean(y_pos), .groups = "drop")

figura_3 <- ggplot(df_plot, aes(x = AUC, y = y_pos, color = Stratum, shape = Stratum)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray60", linewidth = 0.4) +
  geom_hline(data = sep_lines, aes(yintercept = y_sep),
             color = "gray75", linewidth = 0.35, inherit.aes = FALSE) +
  geom_errorbar(aes(xmin = CI_low_p, xmax = CI_high_p), orientation = "y",
                width = 0.08, linewidth = 0.4, na.rm = TRUE) +
  geom_point(aes(size = Stratum), na.rm = TRUE) +
  geom_text(data = sec_labels, aes(y = y_sec, label = label), x = -Inf,
            hjust = 1, size = 3.6, fontface = "bold", color = "gray30",
            inherit.aes = FALSE) +
  facet_wrap(~ Outcome, nrow = 1, scales = "fixed", strip.position = "bottom") +
  scale_size_manual(values = tamanos_str, guide = "none") +
  scale_color_manual(values = colores_str, name = "BMI category") +
  scale_shape_manual(values = formas_str,  name = "BMI category") +
  scale_x_continuous(breaks = auc_breaks, labels = function(x) sprintf("%.2f", x)) +
  coord_cartesian(xlim = auc_lims, clip = "off") +
  scale_y_continuous(breaks = y_labels$y_mid, labels = y_labels$label) +
  labs(x = "AUC (95% CI)", y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    strip.text         = element_text(face = "bold", size = 11, color = "gray20"),
    strip.background   = element_rect(fill = "gray95", color = NA),
    strip.placement    = "outside",
    axis.text.x        = element_text(size = 8.5, color = "gray20", angle = 30, hjust = 1),
    axis.text.y        = element_text(size = 9, color = "gray20"),
    axis.title.x       = element_text(size = 10, margin = margin(t = 6)),
    legend.title       = element_text(face = "bold", size = 11.5),
    legend.text        = element_text(size = 11),
    legend.position    = "bottom",
    panel.grid.major.x = element_line(color = "gray92", linewidth = 0.3),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.background    = element_rect(fill = "white", color = NA),
    panel.background   = element_rect(fill = "white", color = NA),
    plot.margin        = margin(15, 15, 15, 35)
  )

print(figura_3)
