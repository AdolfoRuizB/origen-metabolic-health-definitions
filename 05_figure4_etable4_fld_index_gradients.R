###############################################################################
# Figure 4. Predicted Probability of Fatty Liver Disease Across Adiposity
#           Indices and Metabolic Health Phenotypes
# eTable 4. Phenotype-Dependent Modification of the Association Between
#           Each Index and the Outcomes
#
# Code for: Metabolic Health Definitions and Cardiometabolic Risk
# Stratification in Mexican Adults of the oriGen Project.
#
# Model for each index-outcome pair and definition:
#   outcome ~ z_index * phenotype (6 levels) + age + sex
# P for interaction: likelihood ratio test of the index x phenotype term.
# Holm-adjusted P: MH vs MUH contrast of the per-SD slope (model
#   z_index * MH/MUH + age + sex), Holm-corrected across 26 indices x
#   3 outcomes within each definition.
# Figure 4: FMI (A, B) and WHtR (C, D) for FLD; Definition A in A and C,
#   Definition B in B and D. Predicted probabilities for women at the mean
#   age, between the 5th and 95th percentiles of the index.
# eTable 4: all 26 indices x 3 outcomes under both definitions.
# Fitting all models may take several minutes.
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
# RStudio (Export > Save as PDF, cairo_pdf device) at 10.5 x 6.3 in.
###############################################################################

pkgs <- c("dplyr", "readr", "stringr", "tidyr", "ggplot2", "ggrepel",
          "patchwork", "emmeans")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
invisible(lapply(pkgs, library, character.only = TRUE))

options(width = 220)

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
    EDAD_REGISTRO_RAW = suppressWarnings(as.numeric(PARTICIPANTE.EDAD_REGISTRO)),
    ANIO_NACIMIENTO   = suppressWarnings(as.numeric(PARTICIPANTE.YYYY_NACIMIENTO)),
    EDAD_INBODY_RAW   = suppressWarnings(as.numeric(INBODY.Age)),
    SEXO_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    Sexo = case_when(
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
    ICC       = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    TG        = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    HDL       = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    LDL       = suppressWarnings(as.numeric(METABOLICOS.LDL)),
    CT        = suppressWarnings(as.numeric(METABOLICOS.COLESTEROL)),
    TAS       = suppressWarnings(as.numeric(METABOLICOS.SISTOLICA)),
    TAD       = suppressWarnings(as.numeric(METABOLICOS.DIASTOLICA)),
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
  mutate(
    EDAD_NACIMIENTO = if_else(
      !is.na(ANIO_NACIMIENTO) & ANIO_NACIMIENTO >= 1900 & ANIO_NACIMIENTO <= ANIO_REFERENCIA,
      as.numeric(ANIO_REFERENCIA - ANIO_NACIMIENTO), NA_real_
    ),
    EDAD_REGISTRO   = clip_rango(EDAD_REGISTRO_RAW, 18, 110),
    EDAD_NACIMIENTO = clip_rango(EDAD_NACIMIENTO,   18, 110),
    EDAD_INBODY     = clip_rango(EDAD_INBODY_RAW,   18, 110),
    Edad = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY)
  ) %>%
  # Cleaning of raw variables before calculating the indices
  mutate(
    PESO     = clip_rango(PESO,     30,  300),
    TALLA_CM = clip_rango(TALLA_CM, 130,  220),
    TALLA_M  = clip_rango(TALLA_M,  1.30, 2.20),
    IMC      = clip_rango(IMC,      12,   70),
    CINTURA  = clip_rango(CINTURA,  50,  200),
    ICC      = clip_rango(ICC,     0.6,  1.5),
    GLUCOSA  = clip_rango(GLUCOSA,  40,  600),
    TG       = clip_rango(TG,       20, 2000),
    CT       = clip_rango(CT,       50,  500),
    HDL      = clip_rango(HDL,      10,  150),
    LDL      = clip_rango(LDL,      10,  400),
    TAS      = clip_rango(TAS,      70,  260),
    TAD      = clip_rango(TAD,      40,  160),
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
      IMC >= 18.5 & IMC < 25 ~ "NW",
      IMC >= 25   & IMC < 30 ~ "OW",
      IMC >= 30              ~ "OB",
      TRUE                   ~ NA_character_
    ),

    # -- 26 cardiometabolic indices (formulas in eTable 1) --------------------
    TG_HDL  = TG / HDL,
    CT_HDL  = CT / HDL,
    LDL_HDL = LDL / HDL,
    HDL_LDL = HDL / LDL,
    NO_HDL  = CT - HDL,
    AIP     = log10(TG / HDL),
    TyG     = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0,
                      log((TG * GLUCOSA) / 2), NA_real_),
    LCI     = if_else(!is.na(HDL) & HDL > 0 & !is.na(CT) & !is.na(TG) & !is.na(LDL),
                      (CT * TG * LDL) / HDL, NA_real_),
    ICE     = if_else(!is.na(CINTURA) & !is.na(TALLA_CM) & TALLA_CM >= 130 & TALLA_CM <= 220,
                      CINTURA / TALLA_CM, NA_real_),
    BRI     = if_else(!is.na(CINTURA) & !is.na(TALLA_CM) & TALLA_CM > 0,
                      364.2 - 365.5 * sqrt(pmax(0,
                        1 - ((CINTURA / (2 * pi))^2 / ((TALLA_CM / 2)^2)))),
                      NA_real_),
    RFM     = case_when(
      Sexo == "Male"   & !is.na(TALLA_M) & !is.na(CINTURA) & CINTURA > 0 ~ 64 - 20 * (TALLA_M / (CINTURA / 100)),
      Sexo == "Female" & !is.na(TALLA_M) & !is.na(CINTURA) & CINTURA > 0 ~ 76 - 20 * (TALLA_M / (CINTURA / 100)),
      TRUE ~ NA_real_
    ),
    FMI     = if_else(!is.na(BFM) & !is.na(TALLA_M) & TALLA_M >= 1.30 & TALLA_M <= 2.20,
                      BFM / TALLA_M^2, NA_real_),
    SMI     = if_else(!is.na(SMM) & !is.na(TALLA_M) & TALLA_M >= 1.30 & TALLA_M <= 2.20,
                      SMM / TALLA_M^2, NA_real_),
    GRASA_MUSCULO = if_else(!is.na(BFM) & !is.na(SMM) & SMM > 0, BFM / SMM, NA_real_),
    WWI     = if_else(!is.na(CINTURA) & !is.na(PESO) & PESO > 0, CINTURA / sqrt(PESO), NA_real_),
    ABSI    = if_else(!is.na(IMC) & IMC > 0 & !is.na(TALLA_M) & TALLA_M > 0 & !is.na(CINTURA),
                      CINTURA / (IMC^(2/3) * TALLA_M^(1/2)), NA_real_),
    C_INDEX = if_else(!is.na(PESO) & PESO > 0 & !is.na(TALLA_M) & TALLA_M > 0 & !is.na(CINTURA),
                      (CINTURA / 100) / (0.109 * sqrt(PESO / TALLA_M)), NA_real_),
    FFMI    = if_else(!is.na(PESO) & !is.na(BFM) & !is.na(TALLA_M) & TALLA_M > 0 & PESO > BFM,
                      (PESO - BFM) / TALLA_M^2, NA_real_),
    TyG_IMC     = if_else(!is.na(TyG) & !is.na(IMC), TyG * IMC, NA_real_),
    TyG_CINTURA = if_else(!is.na(TyG) & !is.na(CINTURA), TyG * CINTURA, NA_real_),
    TyG_ICE     = if_else(!is.na(TyG) & !is.na(ICE), TyG * ICE, NA_real_),
    CMI     = if_else(!is.na(ICE) & !is.na(TG) & !is.na(HDL) & HDL > 0, (TG / HDL) * ICE, NA_real_),
    LAP     = case_when(
      Sexo == "Male"   & !is.na(CINTURA) & CINTURA > 65 & !is.na(TG) ~ (CINTURA - 65) * TG,
      Sexo == "Female" & !is.na(CINTURA) & CINTURA > 58 & !is.na(TG) ~ (CINTURA - 58) * TG,
      TRUE ~ NA_real_
    ),
    VAI     = case_when(
      Sexo == "Male"   & !is.na(HDL) & HDL > 0 & !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (39.68 + 1.88 * IMC)) * (TG / 1.03) * (1.31 / HDL),
      Sexo == "Female" & !is.na(HDL) & HDL > 0 & !is.na(IMC) & !is.na(TG) & !is.na(CINTURA) ~
        (CINTURA / (36.58 + 1.89 * IMC)) * (TG / 0.81) * (1.52 / HDL),
      TRUE ~ NA_real_
    ),
    MCMI    = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 &
                        !is.na(HDL) & HDL > 0 & !is.na(ICE),
                      log((TG * GLUCOSA) / HDL) * ICE, NA_real_),
    METS_IR = if_else(!is.na(GLUCOSA) & !is.na(TG) & TG > 0 & GLUCOSA > 0 &
                        !is.na(HDL) & HDL > 0 & !is.na(IMC) & IMC > 0,
                      (log((2 * GLUCOSA) + TG) * IMC) / log(HDL), NA_real_),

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
      Sexo == "Female" & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      Sexo == "Female" & !is.na(ICC) & ICC < 0.95  ~ 0L,
      Sexo == "Male"   & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      Sexo == "Male"   & !is.na(ICC) & ICC < 1.03  ~ 0L,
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
    defA_n = if_else(defA_validos == 5L,
                     defA_cintura + defA_tg + defA_hdl + defA_presion + defA_glucosa,
                     NA_integer_),
    defA_mh = case_when(
      !is.na(defA_n) & defA_n <= 1L ~ "MH",
      !is.na(defA_n) & defA_n >= 2L ~ "MUH",
      TRUE ~ NA_character_
    ),

    # -- 6 phenotypes per definition ------------------------------------------
    pheno6_A = if_else(!is.na(defA_mh) & !is.na(ESTADO_PESO),
                       recode(paste(defA_mh, ESTADO_PESO),
                              "MH NW" = "MHNW", "MUH NW" = "MUHNW",
                              "MH OW" = "MHOW", "MUH OW" = "MUHOW",
                              "MH OB" = "MHO",  "MUH OB" = "MUHO"),
                       NA_character_),
    pheno6_B = if_else(!is.na(defB_mh) & !is.na(ESTADO_PESO),
                       recode(paste(defB_mh, ESTADO_PESO),
                              "MH NW" = "MHNW", "MUH NW" = "MUHNW",
                              "MH OW" = "MHOW", "MUH OW" = "MUHOW",
                              "MH OB" = "MHO",  "MUH OB" = "MUHO"),
                       NA_character_),

    Sexo = factor(Sexo, levels = c("Female", "Male"))
  ) %>%
  filter(
    !is.na(ESTADO_PESO),
    !is.na(Sexo),
    !is.na(defA_mh),
    !is.na(defB_mh)
  )

cat("Analytic sample, N:", format(nrow(datos), big.mark = ","), "\n")

# == Settings ==================================================================

indices_def <- tibble::tribble(
  ~var,            ~label,
  "TG_HDL",        "TG/HDL ratio",
  "CT_HDL",        "TC/HDL ratio",
  "LDL_HDL",       "LDL/HDL ratio",
  "HDL_LDL",       "HDL/LDL ratio",
  "NO_HDL",        "Non-HDL cholesterol",
  "AIP",           "AIP",
  "TyG",           "TyG index",
  "LCI",           "LCI",
  "ICE",           "WHtR",
  "BRI",           "BRI",
  "RFM",           "RFM",
  "FMI",           "FMI",
  "SMI",           "SMI",
  "GRASA_MUSCULO", "Fat-to-muscle ratio",
  "WWI",           "WWI",
  "ABSI",          "ABSI",
  "C_INDEX",       "Conicity index",
  "FFMI",          "FFMI",
  "TyG_IMC",       "TyG-BMI",
  "TyG_CINTURA",   "TyG-waist circumference",
  "TyG_ICE",       "TyG-WHtR",
  "CMI",           "CMI",
  "LAP",           "LAP",
  "VAI",           "VAI",
  "MCMI",          "MCMI",
  "METS_IR",       "METS-IR"
)

outcomes_def <- c("CVD", "FLD", "CKD")

defs_tab <- tibble::tribble(
  ~key, ~pheno_var,  ~mh_var,   ~label,
  "A",  "pheno6_A",  "defA_mh", "Definition A",
  "B",  "pheno6_B",  "defB_mh", "Definition B"
)

orden_6   <- c("MHNW", "MUHNW", "MHOW", "MUHOW", "MHO", "MUHO")
colores_6 <- c("MHNW" = "#2166AC", "MUHNW" = "#92C5DE",
               "MHOW" = "#4DAC26", "MUHOW" = "#B8E186",
               "MHO"  = "#D6604D", "MUHO"  = "#F4A582")

# Figure panels (rows) and x-axis label with units
fig_out     <- "FLD"
fig_indices <- c("FMI", "ICE")
eje_x       <- c(FMI = "FMI, kg/m\u00b2", ICE = "WHtR")

# == Index x phenotype interaction model ======================================

analizar_par <- function(df, idx_var, out_var, pheno_var) {
  d <- df %>%
    transmute(out = .data[[out_var]], idx = .data[[idx_var]],
              pheno = .data[[pheno_var]], Edad, Sexo) %>%
    filter(is.finite(idx), !is.na(out), !is.na(pheno), !is.na(Edad), !is.na(Sexo))

  # Phenotypes with >=30 observations and >=5 events
  ok <- d %>% group_by(pheno) %>%
    summarise(n = n(), ev = sum(out == 1), .groups = "drop") %>%
    filter(n >= 30, ev >= 5) %>% pull(pheno)
  d <- d %>% filter(pheno %in% ok)
  if (n_distinct(d$pheno) < 2) return(NULL)
  d$pheno <- factor(d$pheno, levels = orden_6[orden_6 %in% ok])

  # Standardized index -> OR per 1 SD
  mu <- mean(d$idx); sdv <- sd(d$idx)
  if (!is.finite(sdv) || sdv == 0) return(NULL)
  d$z_idx <- (d$idx - mu) / sdv

  m_full <- tryCatch(glm(out ~ z_idx * pheno + Edad + Sexo, data = d, family = binomial()),
                     error = function(e) NULL)
  m_red  <- tryCatch(glm(out ~ z_idx + pheno + Edad + Sexo, data = d, family = binomial()),
                     error = function(e) NULL)
  if (is.null(m_full) || is.null(m_red)) return(NULL)

  p_int <- tryCatch(anova(m_red, m_full, test = "LRT")[["Pr(>Chi)"]][2],
                    error = function(e) NA_real_)

  # Slope of the index (log-odds per SD) within each phenotype
  emt <- tryCatch(emmeans::emtrends(m_full, ~ pheno, var = "z_idx"), error = function(e) NULL)
  if (is.null(emt)) return(NULL)
  emt_s <- as.data.frame(summary(emt, infer = c(TRUE, TRUE)))
  trend_col <- grep("\\.trend$", names(emt_s), value = TRUE)[1]
  slopes <- tibble(
    pheno   = as.character(emt_s$pheno),
    OR      = exp(emt_s[[trend_col]]),
    OR_low  = exp(emt_s$asymp.LCL),
    OR_high = exp(emt_s$asymp.UCL)
  ) %>%
    # Unstable: non-finite CI or CI >3 orders of magnitude, or OR outside 0.1-10
    mutate(inestable = !is.finite(OR_low) | !is.finite(OR_high) |
             (OR_high / OR_low) > 1000 | OR > 10 | OR < 0.1)

  # Predicted curves: women at the mean age, 5th-95th percentiles of the index
  z_grid <- seq(quantile(d$z_idx, 0.05), quantile(d$z_idx, 0.95), length.out = 80)
  grilla <- expand.grid(z_idx = z_grid, pheno = levels(d$pheno), Edad = mean(d$Edad),
                        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  grilla$pheno <- factor(grilla$pheno, levels = levels(d$pheno))
  grilla$Sexo  <- factor("Female", levels = levels(d$Sexo))
  curvas <- grilla %>%
    mutate(idx_raw = z_idx * sdv + mu,
           prob    = predict(m_full, newdata = grilla, type = "response"))

  list(curvas = curvas, slopes = slopes, p_int = p_int)
}

# MH vs MUH slope contrast (2-level model)
analizar_overall <- function(df, idx_var, out_var, mh_var) {
  d <- df %>%
    transmute(out = .data[[out_var]], idx = .data[[idx_var]],
              mh = .data[[mh_var]], Edad, Sexo) %>%
    filter(is.finite(idx), !is.na(out), !is.na(mh), !is.na(Edad), !is.na(Sexo))
  d$mh <- factor(d$mh, levels = c("MH", "MUH"))
  if (n_distinct(d$mh) < 2) return(NULL)
  sdv <- sd(d$idx); if (!is.finite(sdv) || sdv == 0) return(NULL)
  d$z_idx <- (d$idx - mean(d$idx)) / sdv
  m <- tryCatch(glm(out ~ z_idx * mh + Edad + Sexo, data = d, family = binomial()),
                error = function(e) NULL)
  if (is.null(m)) return(NULL)
  emt <- tryCatch(emmeans::emtrends(m, ~ mh, var = "z_idx"), error = function(e) NULL)
  if (is.null(emt)) return(NULL)
  es   <- as.data.frame(summary(emt, infer = TRUE))
  tcol <- grep("\\.trend$", names(es), value = TRUE)[1]
  V    <- as.matrix(vcov(emt)); est <- es[[tcol]]
  dif  <- est[1] - est[2]
  se   <- sqrt(V[1, 1] + V[2, 2] - 2 * V[1, 2])
  tibble(ROR = exp(as.numeric(dif)), p_raw = 2 * pnorm(-abs(dif / se)))
}

# == All indices x outcomes, by definition (Holm within definition) =========

analizar_definicion <- function(def_row) {
  cat("\nModels |", def_row$label, "|", nrow(indices_def), "indices x",
      length(outcomes_def), "outcomes (this may take several minutes)\n")
  filas <- list()
  for (ov in outcomes_def) {
    for (i in seq_len(nrow(indices_def))) {
      iv  <- indices_def$var[i]
      par <- tryCatch(analizar_par(datos, iv, ov, def_row$pheno_var), error = function(e) NULL)
      ovl <- tryCatch(analizar_overall(datos, iv, ov, def_row$mh_var), error = function(e) NULL)
      filas[[length(filas) + 1L]] <- tibble(
        key = def_row$key, outcome = ov, var = iv, indice = indices_def$label[i],
        p_int     = if (is.null(par)) NA_real_ else par$p_int,
        ROR       = if (is.null(ovl)) NA_real_ else ovl$ROR,
        p_raw     = if (is.null(ovl)) NA_real_ else ovl$p_raw,
        inestable = if (is.null(par)) TRUE else any(par$slopes$inestable)
      )
    }
  }
  bind_rows(filas) %>% mutate(p_adj = p.adjust(p_raw, method = "holm"))
}

tab_holm <- bind_rows(lapply(seq_len(nrow(defs_tab)), function(j) analizar_definicion(defs_tab[j, ])))

get_res <- function(k, ov, v, col) {
  x <- tab_holm[[col]][tab_holm$key == k & tab_holm$outcome == ov & tab_holm$var == v]
  if (length(x) == 0) NA_real_ else x[1]
}

# == Figure 4 ==================================================================

# "= .37" or "< .001"
op_val <- function(s) {
  if (substr(s, 1, 1) %in% c("<", ">")) paste(substr(s, 1, 1), substring(s, 2)) else paste("=", s)
}
etiqueta_p <- function(p_int, p_adj) {
  sprintf('italic(P)*" for interaction %s; Holm-adjusted "*italic(P)*" %s"',
          op_val(fmt_p_jama(p_int)), op_val(fmt_p_jama(p_adj)))
}

hacer_panel <- function(idx_var, def_row, tag) {
  r <- analizar_par(datos, idx_var, fig_out, def_row$pheno_var)
  if (is.null(r)) {
    return(ggplot() + theme_void() + labs(tag = tag) +
             annotate("text", x = 0, y = 0, size = 3,
                      label = paste(idx_var, def_row$label, "- insufficient data")))
  }
  etiquetas <- r$curvas %>% group_by(pheno) %>% slice_max(idx_raw, n = 1) %>% ungroup()
  lab_p <- etiqueta_p(r$p_int, get_res(def_row$key, fig_out, idx_var, "p_adj"))

  ggplot(r$curvas, aes(idx_raw, prob, color = pheno)) +
    geom_line(linewidth = 0.9) +
    ggrepel::geom_text_repel(
      data = etiquetas, aes(label = pheno), size = 2.5, fontface = "bold",
      hjust = 0, direction = "y", nudge_x = diff(range(r$curvas$idx_raw)) * 0.04,
      segment.size = 0.2, segment.alpha = 0.4, box.padding = 0.1,
      min.segment.length = 0, show.legend = FALSE) +
    annotate("text", x = Inf, y = -Inf, label = lab_p, parse = TRUE,
             hjust = 1.03, vjust = -1.2, size = 2.6, color = "gray30") +
    scale_color_manual(values = colores_6) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.18))) +
    scale_y_continuous(labels = function(x) round(x * 100)) +
    labs(x = eje_x[[idx_var]], y = "Predicted probability, %", tag = tag) +
    theme_minimal(base_size = 10) +
    theme(legend.position  = "none",
          panel.grid.minor = element_blank(),
          plot.tag         = element_text(face = "bold", size = 13),
          plot.tag.position = "topleft")
}

# Filled by row: FMI (A = Definition A, B = Definition B); WHtR (C, D)
paneles <- list(); k <- 0
for (iv in fig_indices) {
  for (j in seq_len(nrow(defs_tab))) {
    k <- k + 1
    paneles[[k]] <- hacer_panel(iv, defs_tab[j, ], LETTERS[k])
  }
}

# Column label below each definition
caja_def <- function(txt) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = txt, fontface = "bold", size = 5) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void()
}
cajas <- lapply(defs_tab$label, caja_def)

figura_4 <- wrap_plots(c(paneles, cajas),
                       nrow = length(fig_indices) + 1, ncol = nrow(defs_tab), byrow = TRUE,
                       heights = c(rep(1, length(fig_indices)), 0.12))
print(figura_4)

# OR per SD within each phenotype for the panels shown
tabla_fig4 <- bind_rows(lapply(fig_indices, function(iv) {
  bind_rows(lapply(seq_len(nrow(defs_tab)), function(j) {
    dr <- defs_tab[j, ]
    r  <- analizar_par(datos, iv, fig_out, dr$pheno_var)
    if (is.null(r)) return(NULL)
    sl <- r$slopes %>%
      transmute(pheno, val = sprintf("%.2f (%.2f-%.2f)", OR, OR_low, OR_high)) %>%
      pivot_wider(names_from = pheno, values_from = val)
    bind_cols(tibble(Index = indices_def$label[indices_def$var == iv],
                     Definition = dr$label,
                     `P for interaction` = fmt_p_jama(r$p_int),
                     `Holm-adjusted P`   = fmt_p_jama(get_res(dr$key, fig_out, iv, "p_adj"))),
              sl)
  }))
}))

cat("\n=== Figure 4: OR (95% CI) per 1 SD of the index within each phenotype, FLD ===\n")
print(as.data.frame(tabla_fig4), row.names = FALSE)

# == eTable 4 ==================================================================

fmt_ror <- function(x) ifelse(is.na(x), "NA", sprintf("%.2f", x))

etable_4 <- tab_holm %>%
  select(key, outcome, var, indice, p_int, ROR, p_adj, inestable) %>%
  pivot_wider(names_from = key, values_from = c(p_int, ROR, p_adj, inestable)) %>%
  arrange(match(outcome, outcomes_def), match(var, indices_def$var)) %>%
  transmute(
    Outcome = outcome,
    Index   = indice,
    `A: P for interaction` = fmt_p_jama(p_int_A),
    `A: Ratio of ORs`      = fmt_ror(ROR_A),
    `A: Holm-adjusted P`   = fmt_p_jama(p_adj_A),
    `B: P for interaction` = fmt_p_jama(p_int_B),
    `B: Ratio of ORs`      = fmt_ror(ROR_B),
    `B: Holm-adjusted P`   = fmt_p_jama(p_adj_B),
    Unstable = if_else(inestable_A | inestable_B, "Yes", "")
  )

cat("\n=== eTable 4. Phenotype-dependent modification of the association between each index and the outcomes ===\n")
cat("A, Definition A; B, Definition B. Ratio of ORs = OR per SD in MH / OR per SD in MUH.\n")
cat("Holm correction across", nrow(indices_def) * length(outcomes_def), "tests within each definition.\n\n")
print(as.data.frame(etable_4), row.names = FALSE)
