###############################################################################
# eFigure 1. Participant Flow
#
# Code for: Metabolic Health Definitions and Cardiometabolic Risk
# Stratification in Mexican Adults of the oriGen Project.
#
# Numbers for the participant flow diagram:
#   1. Sequential exclusions up to the analytic population
#   2. Exclusion criteria evaluated independently
#   3. Fasting >=8 h and the glucose component of Definition A (eMethods)
#   4. Components classified as negative without measurement (eMethods)
#   5. BMI categories and source of age
#   6. Missing outcome data within the analytic population
#   7. Summary for the diagram
#
# Definition A: harmonized metabolic syndrome criteria with Latin American
#               waist circumference cutoffs; MUH = 2 or more of 5 components
# Definition B: empirically derived definition (Zembic et al);
#               MUH = 1 or more of 3 components
#
# Analytic population: BMI >=18.5 kg/m2, sex recorded as female or male, and
# metabolic health status classifiable under both definitions.
# Output is printed to the console; no files are written.
###############################################################################

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(tibble)

options(width = 200)

data_path       <- "path/to/questionnaire_data.tsv"   # oriGen questionnaire file (tab-separated)
ANIO_REFERENCIA <- 2025L    # reference year to estimate age from year of birth

base <- read_tsv(data_path, show_col_types = FALSE)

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

fmt_n <- function(n) formatC(n, format = "d", big.mark = ",")

linea <- function(texto, n, den = NULL) {
  pct <- if (!is.null(den) && den > 0) sprintf(" (%.1f%%)", 100 * n / den) else ""
  cat(sprintf("  %-70s %10s%s\n", texto, fmt_n(n), pct))
}

titulo <- function(txt) {
  cat("\n", strrep("=", 90), "\n", txt, "\n", strrep("=", 90), "\n", sep = "")
}

# == Data preparation (unfiltered) ============================================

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

    IMC_RAW     = suppressWarnings(as.numeric(ANTROPOMETRIA.IMC)),
    CINTURA_RAW = suppressWarnings(as.numeric(ANTROPOMETRIA.CIRCUNFERENCIA_CINTURA)),
    ICC_RAW     = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),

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
    IMC         = clip_rango(IMC_RAW,     12,   70),
    CINTURA     = clip_rango(CINTURA_RAW, 50,  200),
    ICC         = clip_rango(ICC_RAW,    0.6,  1.5),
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
    CKD = case_when(
      renal_1 == 1L | renal_2 == 1L | renal_3 == 1L | renal_4 == 1L ~ 1L,
      !is.na(renal_1) | !is.na(renal_2) |
        !is.na(renal_3) | !is.na(renal_4) ~ 0L,
      TRUE ~ NA_integer_
    ),

    # -- Definition B (empirically derived) -----------------------------------
    defB_diabetes = case_when(diabetes == 1L ~ 1L, diabetes == 0L ~ 0L, TRUE ~ NA_integer_),
    defB_presion = case_when(
      (!is.na(TAS) & TAS >= 130) | medicamento_presion == 1L ~ 1L,
      !is.na(TAS) | !is.na(medicamento_presion)              ~ 0L,
      TRUE ~ NA_integer_
    ),
    defB_icc = case_when(
      Sexo_bin == "Female" & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      Sexo_bin == "Female" & !is.na(ICC) & ICC < 0.95  ~ 0L,
      Sexo_bin == "Male"   & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      Sexo_bin == "Male"   & !is.na(ICC) & ICC < 1.03  ~ 0L,
      TRUE ~ NA_integer_
    ),
    defB_validos = rowSums(!is.na(cbind(defB_diabetes, defB_presion, defB_icc))),
    defB_n = if_else(defB_validos == 3L,
                     defB_diabetes + defB_presion + defB_icc, NA_integer_),
    defB_mh = case_when(
      !is.na(defB_n) & defB_n == 0L ~ "MH",
      !is.na(defB_n) & defB_n >= 1L ~ "MUH",
      TRUE ~ NA_character_
    ),

    # -- Definition A (conventional) -----------------------------------------
    defA_cintura = case_when(
      Sexo_bin == "Male"   & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      Sexo_bin == "Male"   & !is.na(CINTURA) & CINTURA < 90  ~ 0L,
      Sexo_bin == "Female" & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      Sexo_bin == "Female" & !is.na(CINTURA) & CINTURA < 80  ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_tg = case_when(
      (!is.na(TG) & TG >= 150) | med_lipidos_bin == 1L ~ 1L,
      !is.na(TG) | !is.na(med_lipidos_bin)             ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_hdl = case_when(
      (Sexo_bin == "Male"   & !is.na(HDL) & HDL < 40) |
        (Sexo_bin == "Female" & !is.na(HDL) & HDL < 50) |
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
    glucosa_autorreporte_pos = (diabetes == 1L | diabetes_tipo1 == 1L |
                                  diabetes_tipo2 == 1L | pastillas_glucosa == 1L |
                                  insulina_glucosa == 1L | tratamiento_azucar == 1L) %in% TRUE,
    defA_glucosa = case_when(
      (!is.na(GLUCOSA) & GLUCOSA >= 100) | glucosa_autorreporte_pos ~ 1L,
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
    defA_mh = case_when(
      !is.na(defA_n) & defA_n <= 1L ~ "MH",
      !is.na(defA_n) & defA_n >= 2L ~ "MUH",
      TRUE ~ NA_character_
    ),

    ESTADO_PESO = case_when(
      !is.na(IMC) & IMC < 18.5             ~ "Underweight",
      !is.na(IMC) & IMC >= 18.5 & IMC < 25 ~ "Normal weight",
      !is.na(IMC) & IMC >= 25   & IMC < 30 ~ "Overweight",
      !is.na(IMC) & IMC >= 30              ~ "Obesity",
      TRUE ~ NA_character_
    )
  )

N0 <- nrow(datos_sin_filtro)

# == 1. Sequential exclusions ==================================================

titulo("1. SEQUENTIAL EXCLUSIONS")

paso0 <- datos_sin_filtro
paso1 <- paso0 %>% filter(!is.na(IMC))
paso2 <- paso1 %>% filter(IMC >= 18.5)
paso3 <- paso2 %>% filter(!is.na(Sexo_bin))
paso4 <- paso3 %>% filter(!is.na(defA_mh))
paso5 <- paso4 %>% filter(!is.na(defB_mh))

excl1 <- paso0 %>% filter(is.na(IMC))

linea("Participants in the database", N0)
cat("\n")
linea("Excluded: missing or implausible BMI (outside 12-70 kg/m2)", nrow(paso0) - nrow(paso1), N0)
linea("    - Missing BMI", sum(is.na(excl1$IMC_RAW)), N0)
linea("    - BMI out of range", sum(!is.na(excl1$IMC_RAW)), N0)
linea("Excluded: underweight (BMI <18.5 kg/m2)", nrow(paso1) - nrow(paso2), N0)
linea("Excluded: missing or uninterpretable sex", nrow(paso2) - nrow(paso3), N0)
linea("Excluded: not classifiable under Definition A", nrow(paso3) - nrow(paso4), N0)
linea("Excluded: not classifiable under Definition B", nrow(paso4) - nrow(paso5), N0)
cat("\n")
linea("Analytic population", nrow(paso5), N0)

cat("\n  Raw sex values among participants excluded for sex:\n")
print(paso2 %>% filter(is.na(Sexo_bin)) %>% count(SEXO_RAW, sort = TRUE), n = Inf)

excl_A <- paso3 %>% filter(is.na(defA_mh))
cat("\n  Missing component among those excluded for Definition A (not mutually exclusive, N =",
    fmt_n(nrow(excl_A)), "):\n")
linea("    - Waist circumference", sum(is.na(excl_A$defA_cintura)), nrow(excl_A))
linea("    - Triglycerides (no TG or treatment data)", sum(is.na(excl_A$defA_tg)), nrow(excl_A))
linea("    - HDL (no HDL or treatment data)", sum(is.na(excl_A$defA_hdl)), nrow(excl_A))
linea("    - Blood pressure (no SBP/DBP or treatment data)", sum(is.na(excl_A$defA_presion)), nrow(excl_A))
linea("    - Glucose (no fasting glucose or self-report)", sum(is.na(excl_A$defA_glucosa)), nrow(excl_A))
linea("    - Two or more components missing", sum(excl_A$defA_validos <= 3L), nrow(excl_A))

excl_B <- paso4 %>% filter(is.na(defB_mh))
cat("\n  Missing component among those excluded for Definition B (not mutually exclusive, N =",
    fmt_n(nrow(excl_B)), "):\n")
linea("    - Diabetes (no response)", sum(is.na(excl_B$defB_diabetes)), nrow(excl_B))
linea("    - Blood pressure (no SBP or treatment data)", sum(is.na(excl_B$defB_presion)), nrow(excl_B))
linea("    - Waist-to-hip ratio", sum(is.na(excl_B$defB_icc)), nrow(excl_B))
linea("        - WHR missing", sum(is.na(excl_B$ICC_RAW)), nrow(excl_B))
linea("        - WHR out of range (0.6-1.5)", sum(!is.na(excl_B$ICC_RAW) & is.na(excl_B$ICC)), nrow(excl_B))

# == 2. Criteria evaluated independently =====================================

titulo("2. EXCLUSION CRITERIA EVALUATED INDEPENDENTLY (over the full database)")

ind <- datos_sin_filtro %>%
  mutate(f_imc  = is.na(IMC),
         f_bajo = !is.na(IMC) & IMC < 18.5,
         f_sexo = is.na(Sexo_bin),
         f_defA = is.na(defA_mh),
         f_defB = is.na(defB_mh),
         n_motivos = f_imc + f_bajo + f_sexo + f_defA + f_defB)

linea("Missing or implausible BMI", sum(ind$f_imc), N0)
linea("Underweight", sum(ind$f_bajo), N0)
linea("Missing sex", sum(ind$f_sexo), N0)
linea("Not classifiable under Definition A", sum(ind$f_defA), N0)
linea("Not classifiable under Definition B", sum(ind$f_defB), N0)
linea("Excluded for a single reason", sum(ind$n_motivos == 1L), N0)
linea("Excluded for 2 or more reasons", sum(ind$n_motivos >= 2L), N0)
linea("Underweight as the only reason", sum(ind$f_bajo & ind$n_motivos == 1L), N0)

datos   <- paso5
N_final <- nrow(datos)

# == 3. Fasting and glucose component (Definition A) =========================

titulo("3. FASTING AND GLUCOSE COMPONENT - DEFINITION A (analytic population)")

datos <- datos %>%
  mutate(
    ayuno_cat = case_when(
      is.na(AYUNO_HORAS)                 ~ "Missing fasting hours",
      AYUNO_HORAS < 8                    ~ "Fasting <8 h",
      AYUNO_HORAS >= 8 & !is.na(GLUCOSA) ~ "Fasting >=8 h with valid glucose",
      AYUNO_HORAS >= 8 & is.na(GLUCOSA)  ~ "Fasting >=8 h without valid glucose",
      TRUE ~ "Other"
    ),
    fuente_glucosa = case_when(
      defA_glucosa == 1L & glucosa_autorreporte_pos  ~ "Positive by self-report (diagnosis or treatment)",
      defA_glucosa == 1L & !glucosa_autorreporte_pos ~ "Positive by fasting glucose >=100 only",
      defA_glucosa == 0L & !is.na(GLUCOSA)           ~ "Negative with measured fasting glucose",
      defA_glucosa == 0L & is.na(GLUCOSA)            ~ "Negative without glucose (negative self-report)",
      TRUE ~ "Other"
    )
  )

cat("\n  Fasting status:\n")
tab <- datos %>% count(ayuno_cat)
for (i in seq_len(nrow(tab))) linea(paste0("    - ", tab$ayuno_cat[i]), tab$n[i], N_final)

cat("\n  Source of the glucose component classification:\n")
tab <- datos %>% count(fuente_glucosa)
for (i in seq_len(nrow(tab))) linea(paste0("    - ", tab$fuente_glucosa[i]), tab$n[i], N_final)

sin_lab <- datos %>% filter(fuente_glucosa == "Negative without glucose (negative self-report)")
cat("\n  Negative glucose without measurement, by Definition A classification:\n")
tab <- sin_lab %>% count(defA_mh)
for (i in seq_len(nrow(tab))) linea(paste0("    - ", tab$defA_mh[i]), tab$n[i], nrow(sin_lab))

vulnerables <- datos %>%
  filter(defA_mh == "MH", defA_n == 1L,
         fuente_glucosa == "Negative without glucose (negative self-report)")
cat("\n  MH under Definition A with 1 component present and glucose not measured\n")
cat("  (percentage of all MH under Definition A):\n")
linea("    - n", nrow(vulnerables), sum(datos$defA_mh == "MH"))

# == 4. Negative components without measurement ================================

titulo("4. COMPONENTS CLASSIFIED AS NEGATIVE WITHOUT MEASUREMENT (analytic population)")
cat("  A component is NA only if all of its sources are missing; without measurement\n")
cat("  and with a 'No' answer to treatment it is classified as 0.\n\n")

linea("Definition A - TG negative without measured TG", sum(datos$defA_tg == 0L & is.na(datos$TG)), N_final)
linea("Definition A - HDL negative without measured HDL", sum(datos$defA_hdl == 0L & is.na(datos$HDL)), N_final)
linea("Definition A - BP negative without SBP or DBP",
      sum(datos$defA_presion == 0L & is.na(datos$TAS) & is.na(datos$TAD)), N_final)
linea("Definition A - Glucose negative without fasting glucose",
      sum(datos$defA_glucosa == 0L & is.na(datos$GLUCOSA)), N_final)
linea("Definition B - BP negative without SBP", sum(datos$defB_presion == 0L & is.na(datos$TAS)), N_final)
linea("Definition A - At least 1 component negative without measurement",
      sum((datos$defA_tg == 0L & is.na(datos$TG)) |
            (datos$defA_hdl == 0L & is.na(datos$HDL)) |
            (datos$defA_presion == 0L & is.na(datos$TAS) & is.na(datos$TAD)) |
            (datos$defA_glucosa == 0L & is.na(datos$GLUCOSA))), N_final)

cat("\n  Diabetes: Definition B uses the general question; Definition A adds type 1/2 and treatment\n")
linea("    - General diabetes = No, but type 1/2 or treatment = Yes",
      sum(datos$diabetes == 0L & datos$glucosa_autorreporte_pos, na.rm = TRUE), N_final)

# == 5. BMI categories and age ================================================

titulo("5. BMI CATEGORIES AND AGE")

cat("\n  BMI categories in the database (valid BMI):\n")
tab <- datos_sin_filtro %>% filter(!is.na(ESTADO_PESO)) %>% count(ESTADO_PESO)
for (i in seq_len(nrow(tab))) linea(paste0("    - ", tab$ESTADO_PESO[i]), tab$n[i], sum(tab$n))

cat("\n  BMI categories in the analytic population:\n")
tab <- datos %>% count(ESTADO_PESO)
for (i in seq_len(nrow(tab))) linea(paste0("    - ", tab$ESTADO_PESO[i]), tab$n[i], N_final)

cat("\n  Age:\n")
linea("    - Raw registration age <18 y (full database)",
      sum(datos_sin_filtro$EDAD_REGISTRO_RAW < 18, na.rm = TRUE), N0)
linea("    - Missing age in the analytic population", sum(is.na(datos$Edad)), N_final)
linea("    - Age from registration", sum(!is.na(datos$EDAD_REGISTRO)), N_final)
linea("    - Age from year of birth",
      sum(is.na(datos$EDAD_REGISTRO) & !is.na(datos$EDAD_NACIMIENTO)), N_final)
linea("    - Age from InBody",
      sum(is.na(datos$EDAD_REGISTRO) & is.na(datos$EDAD_NACIMIENTO) & !is.na(datos$EDAD_INBODY)), N_final)

# == 6. Missing outcomes =======================================================

titulo("6. MISSING OUTCOME DATA (analytic population; not excluded)")

linea("Missing CVD", sum(is.na(datos$CVD)), N_final)
linea("Missing FLD", sum(is.na(datos$higado_bin)), N_final)
linea("Missing CKD", sum(is.na(datos$CKD)), N_final)
linea("At least 1 outcome missing",
      sum(is.na(datos$CVD) | is.na(datos$higado_bin) | is.na(datos$CKD)), N_final)
linea("All 3 outcomes complete",
      sum(!is.na(datos$CVD) & !is.na(datos$higado_bin) & !is.na(datos$CKD)), N_final)
linea("Age, sex, and all 3 outcomes complete",
      sum(!is.na(datos$Edad) & !is.na(datos$CVD) & !is.na(datos$higado_bin) &
            !is.na(datos$CKD)), N_final)

# == 7. Summary for the diagram ===============================================

titulo("7. eFIGURE 1 - SUMMARY FOR THE FLOW DIAGRAM")

flujo <- tibble(
  Step = c(
    "Participants in the oriGen database",
    "Excluded: missing or implausible BMI",
    "Excluded: underweight (BMI <18.5)",
    "Excluded: missing sex",
    "Excluded: unclassifiable under Definition A",
    "Excluded: unclassifiable under Definition B",
    "Analytic sample",
    "   Normal weight",
    "   Overweight",
    "   Obesity",
    "Missing data for >=1 outcome (retained)"
  ),
  No. = c(
    N0,
    nrow(paso0) - nrow(paso1),
    nrow(paso1) - nrow(paso2),
    nrow(paso2) - nrow(paso3),
    nrow(paso3) - nrow(paso4),
    nrow(paso4) - nrow(paso5),
    N_final,
    sum(datos$ESTADO_PESO == "Normal weight"),
    sum(datos$ESTADO_PESO == "Overweight"),
    sum(datos$ESTADO_PESO == "Obesity"),
    sum(is.na(datos$CVD) | is.na(datos$higado_bin) | is.na(datos$CKD))
  )
) %>%
  mutate(No. = fmt_n(No.))

print(as.data.frame(flujo), row.names = FALSE, right = FALSE)
