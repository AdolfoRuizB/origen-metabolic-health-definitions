###############################################################################
# Figure 2. Relative Contribution and Associations of Individual Metabolic
#           Health Criteria With Cardiometabolic Outcomes
#
# Code for: Metabolic Health Definitions and Cardiometabolic Risk
# Stratification in Mexican Adults of the oriGen Project.
#
# A: relative contribution of each criterion (general dominance analysis,
#    McFadden R2, %) by outcome (CVD, FLD, CKD) and definition.
# B: adjusted ORs (95% CI) of each criterion; logistic models including all
#    components of the definition, adjusted for age and sex.
# Console: LR chi-square, dominance weights, ORs, AUC, and DeLong tests.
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
# RStudio (Export > Save as PDF, cairo_pdf device) at 18.1 x 8.3 in.
###############################################################################

pkgs <- c("dplyr", "tidyr", "readr", "stringr", "ggplot2", "pROC", "patchwork")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
invisible(lapply(pkgs, library, character.only = TRUE))

options(width = 200)

data_path       <- "path/to/questionnaire_data.tsv"   # oriGen questionnaire file (tab-separated)
ANIO_REFERENCIA <- 2025L    # reference year to estimate age from year of birth
AJUSTAR_IMC     <- FALSE    # FALSE = age + sex; TRUE = age + sex + BMI

base <- read_tsv(data_path, show_col_types = FALSE,
                 locale = locale(encoding = "latin1"))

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

roc_fija <- function(y, p) pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)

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
    TAD         = clip_rango(TAD,         40,  160),
    EDAD_REGISTRO   = clip_rango(EDAD_REGISTRO_RAW, 18, 110),
    ANIO_NACIMIENTO = clip_rango(ANIO_NACIMIENTO, 1900, ANIO_REFERENCIA),
    EDAD_NACIMIENTO = clip_rango(ANIO_REFERENCIA - ANIO_NACIMIENTO, 18, 110),
    EDAD_INBODY     = clip_rango(EDAD_INBODY_RAW, 18, 110)
  ) %>%
  mutate(
    Edad    = coalesce(EDAD_REGISTRO, EDAD_NACIMIENTO, EDAD_INBODY),
    GLUCOSA = if_else(AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),
    Sexo    = factor(Sexo, levels = c("Female", "Male")),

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
    defB_bin = case_when(
      !is.na(defB_n) & defB_n == 0L ~ 0L,
      !is.na(defB_n) & defB_n >= 1L ~ 1L,
      TRUE ~ NA_integer_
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
    defA_bin = case_when(
      !is.na(defA_n) & defA_n <= 1L ~ 0L,
      !is.na(defA_n) & defA_n >= 2L ~ 1L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(
    !is.na(IMC),
    IMC >= 18.5,
    !is.na(Sexo),
    !is.na(defA_bin),
    !is.na(defB_bin)
  )

cat("Analytic sample, N:", format(nrow(datos), big.mark = ","), "\n")
cat("With valid age (included in the models):", format(sum(!is.na(datos$Edad)), big.mark = ","), "\n")

# == Specifications ============================================================

componentes_def <- list(
  A = c(
    defA_presion = "Blood pressure",
    defA_glucosa = "Glucose / diabetes",
    defA_cintura = "Waist circumference",
    defA_tg      = "Triglycerides",
    defA_hdl     = "Low HDL"
  ),
  B = c(
    defB_presion  = "Blood pressure",
    defB_diabetes = "Glucose / diabetes",
    defB_icc      = "Central adiposity (WHR)"
  )
)
def_label <- c(A = "Definition A", B = "Definition B")
outcomes  <- c(CVD = "CVD", FLD = "FLD", CKD = "CKD")

covariables <- if (AJUSTAR_IMC) c("Edad", "Sexo", "IMC") else c("Edad", "Sexo")
cat("Adjustment covariates:", paste(covariables, collapse = " + "), "\n")

# == Analysis by definition x outcome =========================================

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
  delong_block <- tryCatch(pROC::roc.test(roc_full, roc_cov, method = "delong",
                                          paired = TRUE)$p.value,
                           error = function(e) NA_real_)

  # General dominance: mean increase in McFadden R2 over all subsets of the
  # other criteria (covariates always included)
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

    m_red   <- glm(reformulate(c(setdiff(comps, cmp), covars), outcome),
                   data = d, family = binomial())
    lr_chi2 <- max(0, 2 * (ll_full - as.numeric(logLik(m_red))))
    roc_red <- roc_fija(y, predict(m_red, type = "response"))
    auc_red <- as.numeric(pROC::auc(roc_red))
    dlp     <- tryCatch(pROC::roc.test(roc_full, roc_red, method = "delong",
                                       paired = TRUE)$p.value,
                        error = function(e) NA_real_)

    m_solo   <- glm(reformulate(cmp, outcome), data = d, family = binomial())
    auc_solo <- tryCatch(as.numeric(pROC::auc(roc_fija(y, predict(m_solo, type = "response")))),
                         error = function(e) NA_real_)

    tibble(Component_var = cmp, beta = beta, se = se,
           lr_chi2 = lr_chi2, p_LR = pchisq(lr_chi2, df = 1, lower.tail = FALSE),
           auc_solo = auc_solo, auc_red = auc_red, dAUC = auc_full - auc_red,
           delong_p = dlp)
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

res <- list(); mod <- list()
for (def in names(componentes_def)) {
  mapa <- componentes_def[[def]]; comps <- names(mapa)
  for (out in names(outcomes)) {
    d <- datos %>% select(all_of(c(out, comps, covariables))) %>% tidyr::drop_na()
    if (nrow(d) < 1L || length(unique(d[[out]])) < 2L) next
    r <- analizar(d, out, comps, covariables) %>%
      mutate(Definition = unname(def_label[[def]]),
             Outcome    = unname(outcomes[[out]]),
             Criterion  = unname(mapa[Component_var]))
    res[[paste(def, out)]] <- r
    mod[[paste(def, out)]] <- attr(r, "modelo") %>%
      mutate(Definition = unname(def_label[[def]]),
             Outcome = unname(outcomes[[out]]), .before = 1)
  }
}
master  <- bind_rows(res)
ord_out <- function(x) factor(x, levels = unname(outcomes))

# == Supporting tables ========================================================

tabla_lr <- master %>%
  arrange(Definition, ord_out(Outcome), desc(share_lr)) %>%
  transmute(Definition, Outcome, Criterion,
            `LR chi-square` = round(lr_chi2, 1), df = 1L,
            `P value` = fmt_p_jama(p_LR), `Share, %` = round(share_lr, 1))

tabla_dom <- master %>%
  arrange(Definition, ord_out(Outcome), desc(dom_pct)) %>%
  transmute(Definition, Outcome, Criterion,
            `McFadden R2 increment` = round(McFadden_inc, 4),
            `Dominance weight, %`   = round(dom_pct, 1))

tabla_auc <- master %>%
  arrange(Definition, ord_out(Outcome), desc(dAUC)) %>%
  transmute(Definition, Outcome, Criterion,
            `Adjusted OR (95% CI)`  = sprintf("%.2f (%.2f-%.2f)", OR, OR_lo, OR_hi),
            `AUC, criterion alone`  = round(auc_solo, 3),
            `AUC, full model`       = round(auc_full, 3),
            `AUC, without criterion` = round(auc_red, 3),
            `Delta AUC`             = round(dAUC, 3),
            `DeLong P`              = fmt_p_jama(delong_p))

tabla_modelos <- bind_rows(mod) %>%
  arrange(Definition, ord_out(Outcome)) %>%
  transmute(Definition, Outcome, N, Events = Eventos,
            `AUC, covariates only`       = round(AUC_covars, 3),
            `AUC, full model`            = round(AUC_full, 3),
            `Delta AUC (criteria block)` = round(dAUC_block, 3),
            `DeLong P`                   = fmt_p_jama(DeLong_p_block))

cat("\nModels adjusted for:", if (AJUSTAR_IMC) "age + sex + BMI" else "age + sex", "\n")
cat("\n=== LR chi-square by criterion ===\n");                 print(as.data.frame(tabla_lr),      row.names = FALSE)
cat("\n=== General dominance, McFadden R2 (panel A) ===\n");   print(as.data.frame(tabla_dom),     row.names = FALSE)
cat("\n=== Adjusted ORs (panel B), AUC, and DeLong ===\n");        print(as.data.frame(tabla_auc),     row.names = FALSE)
cat("\n=== Criteria block by definition x outcome ===\n"); print(as.data.frame(tabla_modelos), row.names = FALSE)

# == Figure ====================================================================

colores_criterio <- c(
  "Blood pressure"          = "#2171B5",
  "Glucose / diabetes"      = "#6A51A3",
  "Waist circumference"     = "#D7301F",
  "Central adiposity (WHR)" = "#F16913",
  "Triglycerides"           = "#238B45",
  "Low HDL"                 = "#A1D99B"
)
niveles_criterio <- names(colores_criterio)

# -- Panel A: relative contribution (%) ---------------------------------------
df_dom <- master %>%
  mutate(Criterion  = factor(Criterion, levels = niveles_criterio),
         Outcome    = factor(Outcome, levels = unname(outcomes)),
         Definition = factor(Definition, levels = c("Definition A", "Definition B")),
         etiqueta   = ifelse(dom_pct >= 3, sprintf("%.0f", dom_pct), ""))

fig_dom <- ggplot(df_dom, aes(x = Definition, y = dom_pct, fill = Criterion)) +
  geom_col(width = 0.8, color = "white", linewidth = 0.4,
           position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = etiqueta), position = position_stack(vjust = 0.5, reverse = TRUE),
            color = "white", fontface = "bold", size = 5) +
  facet_wrap(~ Outcome, ncol = 3, strip.position = "bottom") +
  scale_fill_manual(values = colores_criterio, name = "Criterion", breaks = niveles_criterio) +
  scale_x_discrete(labels = c("Definition A" = "Definition\nA",
                              "Definition B" = "Definition\nB")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Relative contribution, %") +
  theme_minimal(base_size = 16) +
  theme(
    strip.text         = element_text(face = "bold", size = 17),
    strip.background   = element_rect(fill = "gray92", color = NA),
    strip.placement    = "outside",
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    axis.text.x        = element_text(size = 13, face = "bold", lineheight = 0.9),
    axis.text.y        = element_text(size = 15),
    axis.title.y       = element_text(size = 16),
    legend.position    = "bottom",
    legend.title       = element_text(size = 16, face = "bold"),
    legend.text        = element_text(size = 15),
    legend.key.size    = unit(18, "pt")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

# -- Panel B: adjusted ORs (95% CI) -------------------------------------------
orden_criterio_y <- c("Low HDL", "Triglycerides", "Blood pressure",
                      "Glucose / diabetes", "Central adiposity (WHR)", "Waist circumference")

df_forest <- master %>%
  mutate(Criterion  = factor(Criterion, levels = orden_criterio_y),
         Outcome    = factor(Outcome, levels = unname(outcomes)),
         Definition = factor(Definition, levels = c("Definition A", "Definition B")))

fig_forest <- ggplot(df_forest, aes(x = OR, y = Criterion, color = Definition)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray40") +
  geom_errorbar(aes(xmin = OR_lo, xmax = OR_hi), width = 0.22, linewidth = 0.9,
                orientation = "y") +
  geom_point(size = 3.6) +
  facet_grid(Definition ~ Outcome, scales = "free_y", space = "free_y", switch = "x") +
  scale_color_manual(values = c("Definition A" = "gray55", "Definition B" = "black"),
                     guide = "none") +
  scale_x_log10(breaks = c(0.5, 1, 2, 3)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
  labs(x = "OR (95% CI)", y = NULL) +
  theme_bw(base_size = 16) +
  theme(
    panel.border     = element_blank(),
    strip.text       = element_text(face = "bold", size = 17),
    strip.background = element_rect(fill = "gray92", color = NA),
    strip.placement  = "outside",
    axis.text.y      = element_text(size = 14),
    axis.text.x      = element_text(size = 15),
    axis.title.x     = element_text(size = 16),
    panel.grid.minor = element_blank()
  ) +
  coord_cartesian(clip = "off")

# -- Composite figure: A | B --------------------------------------------------
tema_tag <- theme(plot.tag = element_text(face = "bold", size = 20),
                  plot.tag.position = "topleft")

figura_2 <-
  ((fig_dom + labs(tag = "A") + tema_tag) |
     (fig_forest + labs(tag = "B") + tema_tag)) +
  plot_layout(widths = c(1, 1.15), guides = "collect") &
  theme(legend.position      = "bottom",
        legend.justification = "left",
        plot.background      = element_rect(fill = "white", color = NA))

print(figura_2)
