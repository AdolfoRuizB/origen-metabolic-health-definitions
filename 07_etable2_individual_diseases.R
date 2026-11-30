###############################################################################
# eTable 2. Prevalence of Individual Diseases Included in the Composite
#           Outcomes
#
# Code for: Metabolic Health Definitions and Cardiometabolic Risk
# Stratification in Mexican Adults of the oriGen Project.
#
# Prevalence of each disease included in CVD, FLD, and CKD: overall, by BMI
# category, and by sex. No. (%) of participants with available data for
# each disease; P values from the chi-square test.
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

options(width = 250)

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

fmt_n <- function(n) formatC(n, format = "d", big.mark = ",")

# No. (%) with 1 decimal; 2 decimals if the percentage is <0.1 or if dec is set
fmt_n_pct <- function(x, dec = NULL) {
  n   <- sum(x == 1L, na.rm = TRUE)
  tot <- sum(!is.na(x))
  if (tot == 0) return(NA_character_)
  pct <- 100 * n / tot
  if (is.null(dec)) dec <- if (pct > 0 & round(pct, 1) < 0.1) 2 else 1
  paste0(fmt_n(n), " (", formatC(pct, format = "f", digits = dec), ")")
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

p_chi <- function(x, grp) {
  df <- data.frame(x = x, g = grp) %>% filter(!is.na(x), !is.na(g))
  tt <- table(df$x, df$g)
  if (nrow(tt) < 2 || ncol(tt) < 2) return(NA_real_)
  suppressWarnings(tryCatch(chisq.test(tt)$p.value, error = function(e) NA_real_))
}

# == Data preparation =========================================================

datos <- base %>%
  transmute(
    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    Sexo_bin = case_when(
      SEXO_RAW %in% c("H", "HOMBRE", "MASCULINO", "MALE", "MAN")        ~ "Male",
      SEXO_RAW %in% c("M", "MUJER", "F", "FEMENINO", "FEMALE", "WOMAN") ~ "Female",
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
    TAD         = clip_rango(TAD,         40,  160)
  ) %>%
  mutate(
    GLUCOSA = if_else(AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),

    # Composite outcomes: 1 if any item is positive; 0 if none is positive and
    # at least one is evaluable; NA if all items are missing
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

    Cat_IMC = case_when(
      IMC >= 18.5 & IMC < 25 ~ "Normal weight",
      IMC >= 25   & IMC < 30 ~ "Overweight",
      IMC >= 30              ~ "Obesity",
      TRUE                   ~ NA_character_
    ),

    # -- Definition B (used only to define the analytic population) ----------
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

    # -- Definition A (used only to define the analytic population) ----------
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
                                        defA_presion, defA_glucosa)))
  ) %>%
  filter(
    !is.na(IMC),
    IMC >= 18.5,
    !is.na(Sexo_bin),
    defA_validos == 5L,
    defB_validos == 3L
  ) %>%
  mutate(Cat_IMC = factor(Cat_IMC, levels = c("Normal weight", "Overweight", "Obesity")))

cat("\nAnalytic sample, N:", fmt_n(nrow(datos)), "\n")

idx_nw <- datos$Cat_IMC == "Normal weight"
idx_ow <- datos$Cat_IMC == "Overweight"
idx_ob <- datos$Cat_IMC == "Obesity"
idx_m  <- datos$Sexo_bin == "Male"
idx_f  <- datos$Sexo_bin == "Female"

# == Row specification ========================================================

spec <- tribble(
  ~Seccion,                 ~Etiqueta,                            ~Variable,
  "Cardiovascular disease", "Any cardiovascular disease",         "CVD",
  "Cardiovascular disease", "Acute myocardial infarction",        "cvd_1",
  "Cardiovascular disease", "Cerebral infarction (stroke)",       "cvd_2",
  "Cardiovascular disease", "Ischemic coronary artery disease",   "cvd_3",
  "Cardiovascular disease", "Peripheral arterial disease",        "cvd_4",
  "Cardiovascular disease", "Atherosclerosis",                    "cvd_5",
  "Cardiovascular disease", "Heart failure",                      "cvd_6",
  "Fatty liver disease",    "Fatty liver disease",                "higado_bin",
  "Chronic kidney disease", "Any chronic kidney disease",         "ENF_RENAL",
  "Chronic kidney disease", "Chronic kidney disease (diagnosis)", "renal_1",
  "Chronic kidney disease", "Renal insufficiency",                "renal_2",
  "Chronic kidney disease", "Dialysis due to renal disease (a)",  "renal_3",
  "Chronic kidney disease", "Hemodialysis (a)",                   "renal_4"
)

# Follow-up questions (asked only of participants reporting kidney disease):
# participants not asked are considered not to have the condition;
# denominator = participants with evaluable CKD
vars_seguimiento <- c("renal_3", "renal_4")

resumir_fila <- function(var, etiqueta) {
  x <- datos[[var]]
  dec <- NULL
  if (var %in% vars_seguimiento) {
    x   <- if_else(is.na(x) & !is.na(datos$ENF_RENAL), 0L, x)
    dec <- 2    # same number of decimals across the row
  }
  tibble(
    Disease = paste0("  ", etiqueta),
    Overall = fmt_n_pct(x, dec),
    NW      = fmt_n_pct(x[idx_nw], dec),
    OW      = fmt_n_pct(x[idx_ow], dec),
    OB      = fmt_n_pct(x[idx_ob], dec),
    P_bmi   = fmt_p_jama(p_chi(x, datos$Cat_IMC)),
    Female  = fmt_n_pct(x[idx_f], dec),
    Male    = fmt_n_pct(x[idx_m], dec),
    P_sex   = fmt_p_jama(p_chi(x, datos$Sexo_bin))
  )
}

fila_seccion <- function(seccion) {
  tibble(Disease = seccion, Overall = "", NW = "", OW = "", OB = "",
         P_bmi = "", Female = "", Male = "", P_sex = "")
}

etable_2 <- bind_rows(lapply(unique(spec$Seccion), function(sec) {
  sub <- spec %>% filter(Seccion == sec)
  bind_rows(fila_seccion(sec),
            bind_rows(lapply(seq_len(nrow(sub)), function(i) {
              resumir_fila(sub$Variable[i], sub$Etiqueta[i])
            })))
}))

names(etable_2) <- c(
  "Disease",
  paste0("Overall (N = ",       fmt_n(nrow(datos)), ")"),
  paste0("Normal weight (n = ", fmt_n(sum(idx_nw)), ")"),
  paste0("Overweight (n = ",    fmt_n(sum(idx_ow)), ")"),
  paste0("Obesity (n = ",       fmt_n(sum(idx_ob)), ")"),
  "P value (BMI)",
  paste0("Female (n = ",        fmt_n(sum(idx_f)),  ")"),
  paste0("Male (n = ",          fmt_n(sum(idx_m)),  ")"),
  "P value (sex)"
)

cat("\nValid denominators by disease:\n")
print(sapply(spec$Variable, function(v) sum(!is.na(datos[[v]]))))
cat("Respondents to the follow-up questions (dialysis / hemodialysis):",
    sum(!is.na(datos$renal_3)), "/", sum(!is.na(datos$renal_4)), "\n")

cat("\n=== eTable 2. Prevalence of Individual Diseases Included in the Composite Outcomes ===\n\n")
print(as.data.frame(etable_2), row.names = FALSE, right = FALSE)

cat("\nData are presented as No. (%) of participants with available data for each condition.\n",
    "P values were obtained from the chi-square test across BMI categories and between sexes.\n",
    "a Asked only of participants reporting kidney disease (", sum(!is.na(datos$renal_3)), " and ",
    sum(!is.na(datos$renal_4)), " respondents, respectively);\n",
    "  participants not asked were considered not to have the condition.\n",
    sep = "")
