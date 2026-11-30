###############################################################################
# Table 1. Participant Characteristics Overall and by Metabolic Health
#          Status Under 2 Operational Definitions
#
# Code for: Metabolic Health Definitions and Cardiometabolic Risk
# Stratification in Mexican Adults of the oriGen Project.
#
# Columns: Overall | Definition A: MH, MUH, P (a) |
#          Definition B: MH, MUH, P (b) | P (c) | P (d)
#   a MH vs MUH within Definition A
#   b MH vs MUH within Definition B
#   c MH under Definition A vs MH under Definition B (overlapping groups)
#   d MUH under Definition A vs MUH under Definition B (overlapping groups)
# Mean (SD) for continuous variables (Kruskal-Wallis test) and No. (%) for
# categorical variables (chi-square test).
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

fmt_mean_sd <- function(x) {
  x <- x[!is.na(x) & is.finite(x)]
  if (length(x) == 0) return(NA_character_)
  paste0(formatC(mean(x), format = "f", digits = 1, big.mark = ","), " (",
         formatC(sd(x),   format = "f", digits = 1, big.mark = ","), ")")
}

fmt_n_pct <- function(x) {
  n   <- sum(x == 1L, na.rm = TRUE)
  tot <- sum(!is.na(x))
  if (tot == 0) return(NA_character_)
  paste0(fmt_n(n), " (", formatC(100 * n / tot, format = "f", digits = 1), ")")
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

p_continuous <- function(x, grp) {
  df <- data.frame(x = x, g = grp) %>% filter(!is.na(x), is.finite(x), !is.na(g))
  if (nrow(df) < 5 || n_distinct(df$g) < 2) return(NA_real_)
  tryCatch(kruskal.test(x ~ g, data = df)$p.value, error = function(e) NA_real_)
}

p_categorical <- function(x, grp) {
  df <- data.frame(x = x, g = grp) %>% filter(!is.na(x), !is.na(g))
  if (nrow(df) < 5) return(NA_real_)
  tt <- table(df$x, df$g)
  if (nrow(tt) < 2 || ncol(tt) < 2) return(NA_real_)
  tryCatch(chisq.test(tt)$p.value, error = function(e) NA_real_)
}

# Descriptive comparison between 2 overlapping subgroups (same participants
# classified by 2 definitions), treated as independent
p_continuous_groups <- function(x_a, x_b) {
  df <- data.frame(x = c(x_a, x_b),
                   g = c(rep("A", length(x_a)), rep("B", length(x_b)))) %>%
    filter(!is.na(x), is.finite(x))
  if (nrow(df) < 5 || n_distinct(df$g) < 2) return(NA_real_)
  tryCatch(kruskal.test(x ~ g, data = df)$p.value, error = function(e) NA_real_)
}

p_categorical_groups <- function(x_a, x_b) {
  df <- data.frame(x = c(x_a, x_b),
                   g = c(rep("A", length(x_a)), rep("B", length(x_b)))) %>%
    filter(!is.na(x))
  if (nrow(df) < 5 || n_distinct(df$g) < 2) return(NA_real_)
  tt <- table(df$x, df$g)
  if (nrow(tt) < 2) return(NA_real_)
  tryCatch(chisq.test(tt)$p.value, error = function(e) NA_real_)
}

# == Data preparation =========================================================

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

    IMC     = suppressWarnings(as.numeric(ANTROPOMETRIA.IMC)),
    PESO    = suppressWarnings(as.numeric(INBODY.Weight)),
    CINTURA = suppressWarnings(as.numeric(ANTROPOMETRIA.CIRCUNFERENCIA_CINTURA)),
    ICC     = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    SMM     = suppressWarnings(as.numeric(INBODY.SMM_Skeletal_Muscle_Mass)),
    BFM     = suppressWarnings(as.numeric(INBODY.BFM_Body_Fat_Mass)),
    PBF     = suppressWarnings(as.numeric(INBODY.PBF_Percent_Body_Fat)),
    FC      = suppressWarnings(as.numeric(METABOLICOS.LATIDOS_POR_MIN)),

    talla_raw = suppressWarnings(as.numeric(ANTROPOMETRIA.ESTATURA)),
    talla_cm  = if_else(talla_raw > 3, talla_raw, talla_raw * 100),
    talla_m   = if_else(talla_raw > 3, talla_raw / 100, talla_raw),

    AYUNO_HORAS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSA_RAW = suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)),
    TG          = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    COL_TOTAL   = suppressWarnings(as.numeric(METABOLICOS.COLESTEROL)),
    HDL         = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    LDL         = suppressWarnings(as.numeric(METABOLICOS.LDL)),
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
    PESO        = clip_rango(PESO,        30,  300),
    talla_cm    = clip_rango(talla_cm,   130,  220),
    talla_m     = clip_rango(talla_m,    1.30, 2.20),
    IMC         = clip_rango(IMC,         12,   70),
    CINTURA     = clip_rango(CINTURA,     50,  200),
    ICC         = clip_rango(ICC,        0.6,  1.5),
    GLUCOSA_RAW = clip_rango(GLUCOSA_RAW, 40,  600),
    TG          = clip_rango(TG,          20, 2000),
    COL_TOTAL   = clip_rango(COL_TOTAL,   50,  500),
    HDL         = clip_rango(HDL,         10,  150),
    LDL         = clip_rango(LDL,         10,  400),
    TAS         = clip_rango(TAS,         70,  260),
    TAD         = clip_rango(TAD,         40,  160),
    PBF         = clip_rango(PBF,          3,   70),
    SMM         = clip_rango(SMM,          5,   70),
    BFM         = clip_rango(BFM,          2,  120),
    EDAD_REGISTRO   = clip_rango(EDAD_REGISTRO_RAW, 18, 110),
    ANIO_NACIMIENTO = clip_rango(ANIO_NACIMIENTO, 1900, ANIO_REFERENCIA),
    EDAD_NACIMIENTO = clip_rango(ANIO_REFERENCIA - ANIO_NACIMIENTO, 18, 110),
    EDAD_INBODY     = clip_rango(EDAD_INBODY_RAW, 18, 110),
    Edad = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
  ) %>%
  mutate(
    GLUCOSA = if_else(AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),

    # Outcomes: 1 if any item is positive; 0 if none is positive and at least
    # one is evaluable; NA if all items are missing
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

    Sexo_male   = if_else(Sexo_bin == "Male",   1L, 0L),
    Sexo_female = if_else(Sexo_bin == "Female", 1L, 0L),
    Normopeso  = if_else(!is.na(IMC) & IMC < 25,             1L, 0L),
    Sobrepeso  = if_else(!is.na(IMC) & IMC >= 25 & IMC < 30, 1L, 0L),
    Obesidad   = if_else(!is.na(IMC) & IMC >= 30,            1L, 0L),
    Edad_lt40  = if_else(!is.na(Edad) & Edad < 40,              1L, 0L),
    Edad_40_59 = if_else(!is.na(Edad) & Edad >= 40 & Edad < 60, 1L, 0L),
    Edad_ge60  = if_else(!is.na(Edad) & Edad >= 60,             1L, 0L),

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
    defA_mh = case_when(
      !is.na(defA_n) & defA_n <= 1L ~ "MH",
      !is.na(defA_n) & defA_n >= 2L ~ "MUH",
      TRUE ~ NA_character_
    )
  )

datos <- datos_sin_filtro %>%
  filter(!is.na(IMC), IMC >= 18.5, !is.na(Sexo_bin), !is.na(defA_mh), !is.na(defB_mh))

# == Cardiometabolic indices (formulas in eTable 1) ============================
# Lipids in mg/dL; waist circumference and height in cm

datos <- datos %>%
  mutate(
    # Biochemical
    TG_HDL  = if_else(!is.na(TG) & !is.na(HDL) & HDL > 0, TG / HDL, NA_real_),
    TC_HDL  = if_else(!is.na(COL_TOTAL) & !is.na(HDL) & HDL > 0, COL_TOTAL / HDL, NA_real_),
    LDL_HDL = if_else(!is.na(LDL) & !is.na(HDL) & HDL > 0, LDL / HDL, NA_real_),
    HDL_LDL = if_else(!is.na(HDL) & !is.na(LDL) & LDL > 0, HDL / LDL, NA_real_),
    NO_HDL  = if_else(!is.na(COL_TOTAL) & !is.na(HDL), COL_TOTAL - HDL, NA_real_),
    AIP     = if_else(!is.na(TG_HDL) & TG_HDL > 0, log10(TG_HDL), NA_real_),
    TyG     = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0,
                      log((TG * GLUCOSA) / 2), NA_real_),
    LCI     = if_else(!is.na(COL_TOTAL) & !is.na(TG) & !is.na(LDL) & !is.na(HDL) & HDL > 0,
                      COL_TOTAL * TG * LDL / HDL, NA_real_),

    # Anthropometric
    ICE  = if_else(!is.na(CINTURA) & !is.na(talla_cm), CINTURA / talla_cm, NA_real_),
    BRI  = if_else(!is.na(CINTURA) & !is.na(talla_cm),
                   364.2 - 365.5 * sqrt(pmax(0,
                     1 - ((CINTURA / (2 * pi))^2 / ((talla_cm / 2)^2)))),
                   NA_real_),
    RFM  = case_when(
      Sexo_bin == "Male"   & !is.na(talla_cm) & !is.na(CINTURA) ~ 64 - 20 * (talla_cm / CINTURA),
      Sexo_bin == "Female" & !is.na(talla_cm) & !is.na(CINTURA) ~ 76 - 20 * (talla_cm / CINTURA),
      TRUE ~ NA_real_
    ),
    FMI  = if_else(!is.na(BFM) & !is.na(talla_m), BFM / talla_m^2, NA_real_),
    SMI  = if_else(!is.na(SMM) & !is.na(talla_m), SMM / talla_m^2, NA_real_),
    GRASA_MUSCULO = if_else(!is.na(BFM) & !is.na(SMM) & SMM > 0, BFM / SMM, NA_real_),
    WWI  = if_else(!is.na(CINTURA) & !is.na(PESO), CINTURA / sqrt(PESO), NA_real_),
    ABSI = if_else(!is.na(IMC) & !is.na(talla_m) & !is.na(CINTURA),
                   CINTURA / (IMC^(2/3) * talla_m^(1/2)), NA_real_),
    CONICIDAD = if_else(!is.na(CINTURA) & !is.na(PESO) & !is.na(talla_m),
                        (CINTURA / 100) / (0.109 * sqrt(PESO / talla_m)), NA_real_),
    FFMI = if_else(!is.na(PESO) & !is.na(BFM) & !is.na(talla_m) & PESO > BFM,
                   (PESO - BFM) / talla_m^2, NA_real_),

    # Composite
    TyG_IMC     = if_else(!is.na(TyG) & !is.na(IMC), TyG * IMC, NA_real_),
    TyG_CINTURA = if_else(!is.na(TyG) & !is.na(CINTURA), TyG * CINTURA, NA_real_),
    TyG_ICE     = if_else(!is.na(TyG) & !is.na(ICE), TyG * ICE, NA_real_),
    CMI         = if_else(!is.na(TG_HDL) & !is.na(ICE), TG_HDL * ICE, NA_real_),
    LAP         = case_when(
      Sexo_bin == "Male"   & !is.na(CINTURA) & !is.na(TG) ~ (CINTURA - 65) * TG,
      Sexo_bin == "Female" & !is.na(CINTURA) & !is.na(TG) ~ (CINTURA - 58) * TG,
      TRUE ~ NA_real_
    ),
    VAI         = case_when(
      Sexo_bin == "Male"   & !is.na(HDL) & !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (39.68 + 1.88 * IMC)) * (TG / 1.03) * (1.31 / HDL),
      Sexo_bin == "Female" & !is.na(HDL) & !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (36.58 + 1.89 * IMC)) * (TG / 0.81) * (1.52 / HDL),
      TRUE ~ NA_real_
    ),
    MCMI        = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 &
                            !is.na(HDL) & HDL > 0 & !is.na(ICE),
                          log((TG * GLUCOSA) / HDL) * ICE, NA_real_),
    METS_IR     = if_else(!is.na(GLUCOSA) & !is.na(TG) & !is.na(HDL) & HDL > 1 & !is.na(IMC),
                          log(2 * GLUCOSA + TG) * IMC / log(HDL), NA_real_)
  )

# == Row specification ========================================================
# Type "sub" = subheading without values; labels in ASCII

spec_tabla <- tribble(
  ~Seccion, ~Etiqueta, ~Variable, ~Tipo,
  "Sociodemographic", "Age, y",            "Edad",        "cont",
  "Sociodemographic", "Age group, y",      NA,            "sub",
  "Sociodemographic", "  <40",             "Edad_lt40",   "cat",
  "Sociodemographic", "  40-59",           "Edad_40_59",  "cat",
  "Sociodemographic", "  >=60",            "Edad_ge60",   "cat",
  "Sociodemographic", "Sex",               NA,            "sub",
  "Sociodemographic", "  Female",          "Sexo_female", "cat",
  "Sociodemographic", "  Male",            "Sexo_male",   "cat",

  "Anthropometric measures", "Height, cm",               "talla_cm", "cont",
  "Anthropometric measures", "Weight, kg",               "PESO",     "cont",
  "Anthropometric measures", "Waist circumference, cm",  "CINTURA",  "cont",
  "Anthropometric measures", "Skeletal muscle mass, kg", "SMM",      "cont",
  "Anthropometric measures", "Body fat mass, kg",        "BFM",      "cont",
  "Anthropometric measures", "Body fat percentage, %",   "PBF",      "cont",

  "Biochemical and clinical markers", "Fasting glucose, mg/dL (e)",      "GLUCOSA",   "cont",
  "Biochemical and clinical markers", "Triglycerides, mg/dL",            "TG",        "cont",
  "Biochemical and clinical markers", "Total cholesterol, mg/dL",        "COL_TOTAL", "cont",
  "Biochemical and clinical markers", "HDL cholesterol, mg/dL",          "HDL",       "cont",
  "Biochemical and clinical markers", "LDL cholesterol, mg/dL",          "LDL",       "cont",
  "Biochemical and clinical markers", "Systolic blood pressure, mm Hg",  "TAS",       "cont",
  "Biochemical and clinical markers", "Diastolic blood pressure, mm Hg", "TAD",       "cont",
  "Biochemical and clinical markers", "Heart rate, beats/min",           "FC",        "cont",

  "Biochemical indices", "TG/HDL ratio",               "TG_HDL",  "cont",
  "Biochemical indices", "TC/HDL ratio",               "TC_HDL",  "cont",
  "Biochemical indices", "LDL/HDL ratio",              "LDL_HDL", "cont",
  "Biochemical indices", "HDL/LDL ratio",              "HDL_LDL", "cont",
  "Biochemical indices", "Non-HDL cholesterol, mg/dL", "NO_HDL",  "cont",
  "Biochemical indices", "AIP",                        "AIP",     "cont",
  "Biochemical indices", "TyG",                        "TyG",     "cont",
  "Biochemical indices", "LCI",                        "LCI",     "cont",

  "Anthropometric and body composition indices", "BMI, kg/m\u00b2",     "IMC",           "cont",
  "Anthropometric and body composition indices", "BMI category",        NA,              "sub",
  "Anthropometric and body composition indices", "  Normal weight",     "Normopeso",     "cat",
  "Anthropometric and body composition indices", "  Overweight",        "Sobrepeso",     "cat",
  "Anthropometric and body composition indices", "  Obesity",           "Obesidad",      "cat",
  "Anthropometric and body composition indices", "WHtR",                "ICE",           "cont",
  "Anthropometric and body composition indices", "BRI",                 "BRI",           "cont",
  "Anthropometric and body composition indices", "RFM",                 "RFM",           "cont",
  "Anthropometric and body composition indices", "FMI, kg/m\u00b2",     "FMI",           "cont",
  "Anthropometric and body composition indices", "SMI, kg/m\u00b2",     "SMI",           "cont",
  "Anthropometric and body composition indices", "Fat-to-muscle ratio", "GRASA_MUSCULO", "cont",
  "Anthropometric and body composition indices", "WWI",                 "WWI",           "cont",
  "Anthropometric and body composition indices", "ABSI",                "ABSI",          "cont",
  "Anthropometric and body composition indices", "Conicity index",      "CONICIDAD",     "cont",
  "Anthropometric and body composition indices", "FFMI, kg/m\u00b2",    "FFMI",          "cont",

  "Composite indices", "TyG-BMI",                 "TyG_IMC",     "cont",
  "Composite indices", "TyG-waist circumference", "TyG_CINTURA", "cont",
  "Composite indices", "TyG-WHtR",                "TyG_ICE",     "cont",
  "Composite indices", "CMI",                     "CMI",         "cont",
  "Composite indices", "LAP",                     "LAP",         "cont",
  "Composite indices", "VAI",                     "VAI",         "cont",
  "Composite indices", "MCMI",                    "MCMI",        "cont",
  "Composite indices", "METS-IR",                 "METS_IR",     "cont",

  "Outcomes", "Cardiovascular disease", "CVD",        "cat",
  "Outcomes", "Fatty liver disease",    "higado_bin", "cat",
  "Outcomes", "Chronic kidney disease", "ENF_RENAL",  "cat"
)

# == Table construction =======================================================

idx_mh_a  <- datos$defA_mh == "MH"
idx_muh_a <- datos$defA_mh == "MUH"
idx_mh_b  <- datos$defB_mh == "MH"
idx_muh_b <- datos$defB_mh == "MUH"

resumir_fila <- function(var, etiqueta, tipo) {
  if (tipo == "sub") {
    return(tibble(Characteristic = paste0("  ", etiqueta), Overall = "", A_MH = "",
                  A_MUH = "", P_a = "", B_MH = "", B_MUH = "", P_b = "", P_c = "", P_d = ""))
  }
  x <- datos[[var]]
  if (tipo == "cont") {
    fmt <- fmt_mean_sd
    p1  <- p_continuous(x, datos$defA_mh)
    p2  <- p_continuous(x, datos$defB_mh)
    p3  <- p_continuous_groups(x[idx_mh_a],  x[idx_mh_b])
    p4  <- p_continuous_groups(x[idx_muh_a], x[idx_muh_b])
  } else {
    fmt <- fmt_n_pct
    p1  <- p_categorical(x, datos$defA_mh)
    p2  <- p_categorical(x, datos$defB_mh)
    p3  <- p_categorical_groups(x[idx_mh_a],  x[idx_mh_b])
    p4  <- p_categorical_groups(x[idx_muh_a], x[idx_muh_b])
  }
  tibble(
    Characteristic = paste0("  ", etiqueta),
    Overall = fmt(x),
    A_MH  = fmt(x[idx_mh_a]),  A_MUH = fmt(x[idx_muh_a]), P_a = fmt_p_jama(p1),
    B_MH  = fmt(x[idx_mh_b]),  B_MUH = fmt(x[idx_muh_b]), P_b = fmt_p_jama(p2),
    P_c = fmt_p_jama(p3), P_d = fmt_p_jama(p4)
  )
}

fila_seccion <- function(seccion) {
  tibble(Characteristic = seccion, Overall = "", A_MH = "", A_MUH = "", P_a = "",
         B_MH = "", B_MUH = "", P_b = "", P_c = "", P_d = "")
}

tabla_1 <- bind_rows(lapply(unique(spec_tabla$Seccion), function(sec) {
  sub <- spec_tabla %>% filter(Seccion == sec)
  bind_rows(fila_seccion(sec),
            bind_rows(lapply(seq_len(nrow(sub)), function(i) {
              resumir_fila(sub$Variable[i], sub$Etiqueta[i], sub$Tipo[i])
            })))
}))

# 2-level header: Definition A | Definition B | Between definitions
names(tabla_1) <- c(
  "Characteristic",
  paste0("Overall (N = ", fmt_n(nrow(datos)), ")"),
  paste0("A: MH (n = ",  fmt_n(sum(idx_mh_a)),  ")"),
  paste0("A: MUH (n = ", fmt_n(sum(idx_muh_a)), ")"),
  "A: P value (a)",
  paste0("B: MH (n = ",  fmt_n(sum(idx_mh_b)),  ")"),
  paste0("B: MUH (n = ", fmt_n(sum(idx_muh_b)), ")"),
  "B: P value (b)",
  "MH, A vs B (c)",
  "MUH, A vs B (d)"
)

cat("\n=== Table 1. Participant Characteristics Overall and by Metabolic Health Status Under 2 Operational Definitions ===\n")
cat("Values are No. (%) unless otherwise indicated; continuous variables are mean (SD).\n")
cat("A, Definition A; B, Definition B. Last 2 columns: P values between definitions.\n\n")
print(as.data.frame(tabla_1), row.names = FALSE, right = FALSE)

cat("\n",
    "Data are presented as mean (SD) for continuous variables and No. (%) for categorical\n",
    "variables. P values were obtained from the Kruskal-Wallis test for continuous variables\n",
    "and the chi-square test for categorical variables. Cardiometabolic indices are grouped as\n",
    "biochemical, anthropometric, and composite indices (formulas in eTable 1 in Supplement 1).\n",
    "Because both definitions were applied to the same participants, cross-definition\n",
    "comparisons involve overlapping groups and are descriptive rather than paired.\n",
    "a MH vs MUH participants within Definition A.\n",
    "b MH vs MUH participants within Definition B.\n",
    "c Participants classified as MH under Definition A vs those classified as MH under Definition B.\n",
    "d Participants classified as MUH under Definition A vs those classified as MUH under Definition B.\n",
    "e Fasting glucose was evaluated only in participants reporting >=8 h of fasting.\n",
    sep = "")
