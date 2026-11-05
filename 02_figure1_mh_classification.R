###############################################################################
# Figure 1. Prevalence and reclassification of metabolic health phenotypes
# under Definition A and Definition B, by BMI category and in the total
# population
#
# Data: oriGen Project, data release of July 2026. Individual participant
# data are not included in this repository; they are available upon
# specific request to the oriGen Project.
#
# Output (printed to the graphics device and console; no files are written):
#   - Figure 1, panels a-d: alluvial plots showing the proportion of
#     metabolically healthy (MH) and metabolically unhealthy (MUH)
#     participants under Definition A and Definition B, and their
#     reclassification between definitions, among participants with
#     normal weight (a), overweight (b), and obesity (c), and in the total
#     population (d). Percentages are relative to each BMI stratum.
#   - Console summaries (numbers reported in the Results):
#       * analytical sample sizes
#       * prevalence of MH/MUH by definition and BMI category
#       * reclassification between definitions (2 x 2 tables)
#       * percentage agreement and discordance (total and by direction)
#       * Cohen's kappa with 95% CI (Fleiss, Cohen, and Everitt variance)
#       * McNemar's test (chi-square with continuity correction)
#
# Definition A: harmonised metabolic syndrome criteria with Latin American
#               waist-circumference cut-offs; MUH = 2 or more of 5 components
# Definition B: empirically derived definition (Zembic and colleagues);
#               MUH = 1 or more of 3 components
#
# Analytical population: BMI >= 18.5 kg/m2, sex recorded as female or male,
# and metabolic health status resolvable under both definitions.
#
# R version 4.6.0
# Packages: dplyr, readr, stringr, tidyr, ggplot2 (>= 3.5.0), ggalluvial,
#           patchwork
###############################################################################

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(ggplot2)
library(ggalluvial)
library(patchwork)

# Path to the oriGen questionnaire data file (tab-separated).
# Column names correspond to the original oriGen data release.
data_path <- "path/to/oriGen_questionnaire_data.tsv"
raw_data  <- read_tsv(data_path, show_col_types = FALSE)

# -- Helper functions ---------------------------------------------------------

# Harmonises free-text responses: upper case, no accents, single spaces.
normalise_text <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- iconv(x, from = "", to = "UTF-8", sub = "")
  x <- trimws(x)
  x <- str_to_upper(x)
  x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT", sub = "")
  gsub("[[:space:]]+", " ", x)
}

# Converts yes/no responses (Spanish or English) to 1/0. normalise_text()
# removes accents, so "SI" also covers the accented variant.
# Responses that cannot be interpreted are set to NA.
safe_bool <- function(x) {
  y <- normalise_text(x)
  case_when(
    y %in% c("TRUE", "VERDADERO", "SI", "1", "YES") ~ 1L,
    y %in% c("FALSE", "FALSO", "NO", "0")           ~ 0L,
    TRUE                                            ~ NA_integer_
  )
}

# Values outside the prespecified physiological range [lo, hi] are set to NA.
clip_range <- function(x, lo, hi) {
  if_else(!is.na(x) & x >= lo & x <= hi, x, NA_real_)
}

# -- Data preparation ---------------------------------------------------------

dat <- raw_data %>%
  transmute(
    SEX_RAW = str_to_upper(trimws(as.character(PARTICIPANTE.SEXO))),
    SEX = case_when(
      SEX_RAW %in% c("H", "HOMBRE", "MASCULINO", "MALE", "MAN")         ~ "Male",
      SEX_RAW %in% c("M", "MUJER", "F", "FEMENINO", "FEMALE", "WOMAN") ~ "Female",
      TRUE ~ NA_character_
    ),

    BMI           = suppressWarnings(as.numeric(ANTROPOMETRIA.IMC)),
    WAIST         = suppressWarnings(as.numeric(ANTROPOMETRIA.CIRCUNFERENCIA_CINTURA)),
    WHR           = suppressWarnings(as.numeric(INBODY.WHR_Waist_Hip_Ratio)),
    TG            = suppressWarnings(as.numeric(METABOLICOS.TRIGLICERIDOS)),
    HDL           = suppressWarnings(as.numeric(METABOLICOS.HDL)),
    SBP           = suppressWarnings(as.numeric(METABOLICOS.SISTOLICA)),
    DBP           = suppressWarnings(as.numeric(METABOLICOS.DIASTOLICA)),
    FASTING_HOURS = suppressWarnings(as.numeric(ANTROPOMETRIA.HORAS_AYUNO)),
    GLUCOSE_RAW   = suppressWarnings(as.numeric(METABOLICOS.GLUCOSA)),

    # Self-reported diabetes and glucose-lowering treatment
    diabetes                 = safe_bool(HISTORIA_MEDICA.DIABETES),
    diabetes_type1           = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO1),
    diabetes_type2           = safe_bool(HISTORIA_MEDICA.DIABETES_TIPO2),
    glucose_lowering_oral    = safe_bool(HISTORIA_MEDICA.PASTILL_CONTROL_AZUCAR),
    glucose_lowering_insulin = safe_bool(HISTORIA_MEDICA.INSULINA_CONTROL_AZUCAR),
    glucose_lowering_any     = safe_bool(HISTORIA_MEDICA.TRATAMIENTO_AZUCAR),

    # Antihypertensive and lipid-lowering treatment
    antihypertensive = safe_bool(HISTORIA_MEDICA.PASTILLAS_PRESION_ALTA),
    lipid_lowering   = safe_bool(HISTORIA_MEDICA.TRATA_MEDICAMENTO)
  ) %>%

  # Prespecified physiological ranges (same as in the Table 1 script)
  mutate(
    BMI         = clip_range(BMI,          12,   70),
    WAIST       = clip_range(WAIST,        50,  200),
    WHR         = clip_range(WHR,         0.6,  1.5),
    GLUCOSE_RAW = clip_range(GLUCOSE_RAW,  40,  600),
    TG          = clip_range(TG,           20, 2000),
    HDL         = clip_range(HDL,          10,  150),
    SBP         = clip_range(SBP,          70,  260),
    DBP         = clip_range(DBP,          40,  160)
  ) %>%

  mutate(
    # Glucose is considered a fasting value only after >= 8 h of fasting.
    GLUCOSE = if_else(
      !is.na(FASTING_HOURS) & FASTING_HOURS >= 8,
      GLUCOSE_RAW,
      NA_real_
    ),

    BMI_CATEGORY = case_when(
      BMI >= 18.5 & BMI < 25 ~ "Normal weight",
      BMI >= 25   & BMI < 30 ~ "Overweight",
      BMI >= 30              ~ "Obesity",
      TRUE                   ~ NA_character_
    ),

    # -------------------------------------------------------------------------
    # METABOLIC HEALTH DEFINITIONS
    #
    # Component coding: 1 = present; 0 = absent.
    # Handling of partially missing data within a component:
    #   - 1 if any of its evaluable criteria is met (measured value meets the
    #     cut-off, or the corresponding diagnosis or treatment is reported);
    #   - 0 if none is met and at least one criterion is evaluable;
    #   - NA only if all criteria are missing, uninterpretable, or out of range.
    # Single-variable components are NA when that variable is missing.
    # A definition is resolvable only when all of its components are non-missing.
    # -------------------------------------------------------------------------

    # ============================ DEFINITION B ==============================
    # MUH if 1 or more of 3 components are present.

    # B1) Self-reported diabetes
    defB_diabetes = case_when(
      diabetes == 1L ~ 1L,
      diabetes == 0L ~ 0L,
      TRUE ~ NA_integer_
    ),

    # B2) Systolic blood pressure >= 130 mm Hg or antihypertensive treatment
    defB_bp = case_when(
      (!is.na(SBP) & SBP >= 130) |
        antihypertensive == 1L ~ 1L,

      !is.na(SBP) |
        !is.na(antihypertensive) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # B3) Waist-to-hip ratio >= 0.95 in women or >= 1.03 in men
    defB_whr = case_when(
      SEX == "Female" & !is.na(WHR) & WHR >= 0.95 ~ 1L,
      SEX == "Female" & !is.na(WHR) & WHR <  0.95 ~ 0L,
      SEX == "Male"   & !is.na(WHR) & WHR >= 1.03 ~ 1L,
      SEX == "Male"   & !is.na(WHR) & WHR <  1.03 ~ 0L,
      TRUE ~ NA_integer_
    ),

    defB_valid_components = rowSums(!is.na(cbind(
      defB_diabetes,
      defB_bp,
      defB_whr
    ))),

    defB_n = if_else(
      defB_valid_components == 3L,
      defB_diabetes + defB_bp + defB_whr,
      NA_integer_
    ),

    defB_muh = case_when(
      !is.na(defB_n) & defB_n == 0L ~ 0L,
      !is.na(defB_n) & defB_n >= 1L ~ 1L,
      TRUE ~ NA_integer_
    ),

    # ============================ DEFINITION A ==============================
    # MH = 0-1 components; MUH = 2 or more of 5 components.

    # A1) Waist circumference >= 90 cm in men or >= 80 cm in women
    defA_waist = case_when(
      SEX == "Male"   & !is.na(WAIST) & WAIST >= 90 ~ 1L,
      SEX == "Male"   & !is.na(WAIST) & WAIST <  90 ~ 0L,
      SEX == "Female" & !is.na(WAIST) & WAIST >= 80 ~ 1L,
      SEX == "Female" & !is.na(WAIST) & WAIST <  80 ~ 0L,
      TRUE ~ NA_integer_
    ),

    # A2) Triglycerides >= 150 mg/dL or lipid-lowering treatment
    defA_tg = case_when(
      (!is.na(TG) & TG >= 150) |
        lipid_lowering == 1L ~ 1L,

      !is.na(TG) |
        !is.na(lipid_lowering) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # A3) HDL cholesterol < 40 mg/dL in men or < 50 mg/dL in women,
    #     or lipid-lowering treatment
    defA_hdl = case_when(
      (SEX == "Male"   & !is.na(HDL) & HDL < 40) |
        (SEX == "Female" & !is.na(HDL) & HDL < 50) |
        lipid_lowering == 1L ~ 1L,

      !is.na(HDL) |
        !is.na(lipid_lowering) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # A4) Systolic >= 130 mm Hg, diastolic >= 85 mm Hg, or antihypertensive
    #     treatment
    defA_bp = case_when(
      (!is.na(SBP) & SBP >= 130) |
        (!is.na(DBP) & DBP >= 85) |
        antihypertensive == 1L ~ 1L,

      !is.na(SBP) |
        !is.na(DBP) |
        !is.na(antihypertensive) ~ 0L,

      TRUE ~ NA_integer_
    ),

    # A5) Fasting glucose >= 100 mg/dL, self-reported diabetes (any type),
    #     or glucose-lowering treatment (oral agents, insulin, or any)
    defA_glucose = case_when(
      (!is.na(GLUCOSE) & GLUCOSE >= 100) |
        diabetes == 1L |
        diabetes_type1 == 1L |
        diabetes_type2 == 1L |
        glucose_lowering_oral == 1L |
        glucose_lowering_insulin == 1L |
        glucose_lowering_any == 1L ~ 1L,

      !is.na(GLUCOSE) |
        !is.na(diabetes) |
        !is.na(diabetes_type1) |
        !is.na(diabetes_type2) |
        !is.na(glucose_lowering_oral) |
        !is.na(glucose_lowering_insulin) |
        !is.na(glucose_lowering_any) ~ 0L,

      TRUE ~ NA_integer_
    ),

    defA_valid_components = rowSums(!is.na(cbind(
      defA_waist,
      defA_tg,
      defA_hdl,
      defA_bp,
      defA_glucose
    ))),

    defA_n = if_else(
      defA_valid_components == 5L,
      defA_waist + defA_tg + defA_hdl + defA_bp + defA_glucose,
      NA_integer_
    ),

    defA_muh = case_when(
      !is.na(defA_n) & defA_n <= 1L ~ 0L,
      !is.na(defA_n) & defA_n >= 2L ~ 1L,
      TRUE ~ NA_integer_
    )
  ) %>%

  # Analytical population (same as Table 1)
  filter(
    !is.na(BMI),
    BMI >= 18.5,
    !is.na(SEX),
    !is.na(defA_muh),
    !is.na(defB_muh)
  ) %>%

  mutate(
    BMI_CATEGORY = factor(
      BMI_CATEGORY,
      levels = c("Normal weight", "Overweight", "Obesity")
    )
  )

# -- Analytical sample sizes (should match Table 1) --------------------------

sample_sizes <- tibble(
  Group = c(
    "Total",
    "Definition A, MH",
    "Definition A, MUH",
    "Definition B, MH",
    "Definition B, MUH",
    "Normal weight",
    "Overweight",
    "Obesity"
  ),
  N = c(
    nrow(dat),
    sum(dat$defA_muh == 0L),
    sum(dat$defA_muh == 1L),
    sum(dat$defB_muh == 0L),
    sum(dat$defB_muh == 1L),
    sum(dat$BMI_CATEGORY == "Normal weight"),
    sum(dat$BMI_CATEGORY == "Overweight"),
    sum(dat$BMI_CATEGORY == "Obesity")
  )
)

cat("\n=== Analytical sample sizes ===\n")
print(sample_sizes, n = Inf)

# Internal check: categories must add up to the total.
stopifnot(
  sum(dat$defA_muh == 0L) + sum(dat$defA_muh == 1L) == nrow(dat),
  sum(dat$defB_muh == 0L) + sum(dat$defB_muh == 1L) == nrow(dat),
  sum(!is.na(dat$BMI_CATEGORY)) == nrow(dat)
)

# =============================================================================
# FIGURE SETTINGS
# =============================================================================

panel_order <- c("Normal weight", "Overweight", "Obesity", "Total")

strata <- list(
  list(label = "Normal weight", df = dat %>% filter(BMI_CATEGORY == "Normal weight")),
  list(label = "Overweight",    df = dat %>% filter(BMI_CATEGORY == "Overweight")),
  list(label = "Obesity",       df = dat %>% filter(BMI_CATEGORY == "Obesity")),
  list(label = "Total",         df = dat)
)
names(strata) <- vapply(strata, function(s) s$label, character(1))

status_colours    <- c("MH" = "#6ABF69", "MUH" = "#F4A460")
definition_labels <- c("Definition A", "Definition B")
panel_tags        <- c("a", "b", "c", "d")   # lower case, as requested by the journal

# Placement of the label of each block according to its height (% of panel):
#   >= two_line_threshold -> inside the block, on two lines ("MH" / "44.1%")
#   >= one_line_threshold -> inside the block, on one line ("MH 4.2%"), smaller
#   <  one_line_threshold -> outside the block (left of A / right of B)
two_line_threshold <- 9
one_line_threshold <- 3.5

# Text sizes
block_text_size <- 3.4   # MH/MUH label and % inside the blocks
flow_text_size  <- 3.2   # % of discordant flows

# Text colours
block_text_colour    <- "white"   # labels inside the blocks
flow_text_colour     <- "white"   # % of discordant flows
external_text_colour <- "white"   # labels of small blocks drawn outside them
# Note: external labels are drawn on a white background. If any block is
# smaller than one_line_threshold, use external_text_colour <- "gray20" (or
# lower one_line_threshold) so that the label remains visible.

flow_label_gap <- 0.02   # horizontal gap (x units) between block edge and flow %
block_width    <- 1/4    # width of the Definition A and B blocks
top_margin     <- 12     # top margin of each panel (pt)

fmt_pct <- function(x) paste0(formatC(x, format = "f", digits = 1), "%")

# =============================================================================
# CROSS-CLASSIFICATION (A x B) BY STRATUM
# =============================================================================

cross_cells <- function(df) {
  N <- nrow(df)
  df %>%
    mutate(
      A = factor(if_else(defA_muh == 0L, "MH", "MUH"), levels = c("MH", "MUH")),
      B = factor(if_else(defB_muh == 0L, "MH", "MUH"), levels = c("MH", "MUH"))
    ) %>%
    count(A, B, name = "n", .drop = FALSE) %>%
    mutate(
      N          = N,
      pct        = 100 * n / N,      # unrounded, so the stack sums to 100
      discordant = A != B
    )
}

cells <- lapply(strata, function(s) cross_cells(s$df))

# =============================================================================
# ALLUVIAL PANEL WITH PERCENTAGES
# =============================================================================
# Label positions are taken from the built plot (layer_data), so they match
# exactly the blocks and flows drawn by ggalluvial.
#
# Discordant flows (percentage only):
#   A MH  -> B MUH : right of the Definition A block, at the centre of the flow
#                    where it leaves Definition A.
#   A MUH -> B MH  : left of the Definition B block, at the centre of the flow
#                    where it reaches Definition B.

make_alluvial <- function(cel, stratum_label, panel_tag, show_y_axis) {

  cel <- cel %>% mutate(Panel_label = stratum_label)

  base_plot <- ggplot(cel, aes(axis1 = A, axis2 = B, y = pct)) +
    geom_alluvium(aes(fill = A), alpha = 0.6, width = block_width) +
    geom_stratum(aes(fill = after_stat(stratum)), width = block_width,
                 color = "white", linewidth = 0.6)

  # -- Block positions --
  # suppressWarnings: ggalluvial warns "Some strata appear at multiple axes"
  # because MH and MUH exist on both axes. This is expected.
  block_data <- suppressWarnings(layer_data(base_plot, 2)) %>%
    transmute(
      x, ymin, ymax,
      status = as.character(stratum),
      height = ymax - ymin,
      y_mid  = (ymin + ymax) / 2
    ) %>%
    mutate(
      type = case_when(
        height >= two_line_threshold ~ "two_lines",
        height >= one_line_threshold ~ "one_line",
        TRUE                         ~ "external"
      ),
      label = if_else(type == "two_lines",
                      paste0(status, "\n", fmt_pct(height)),
                      paste0(status, " ", fmt_pct(height))),
      # External labels: left of A and right of B
      x_lab = case_when(
        type != "external" ~ x,
        x < 1.5            ~ x - block_width / 2 - 0.03,
        TRUE               ~ x + block_width / 2 + 0.03
      ),
      hjust = case_when(type != "external" ~ 0.5, x < 1.5 ~ 1, TRUE ~ 0)
    )

  # -- Discordant flow positions --
  flow_layer <- suppressWarnings(layer_data(base_plot, 1))
  # Each alluvium has one row at x = 1 (A) and one at x = 2 (B)
  flows <- flow_layer %>%
    arrange(alluvium, x) %>%
    group_by(alluvium) %>%
    summarise(
      A       = as.character(stratum[x == 1]),
      B       = as.character(stratum[x == 2]),
      y_A     = (ymin[x == 1] + ymax[x == 1]) / 2,
      y_B     = (ymin[x == 2] + ymax[x == 2]) / 2,
      pct     = ymax[x == 1] - ymin[x == 1],
      .groups = "drop"
    ) %>%
    filter(A != B, pct > 0) %>%
    mutate(
      label = fmt_pct(pct),
      x_lab = if_else(A == "MH",
                      1 + block_width / 2 + flow_label_gap,   # right of A
                      2 - block_width / 2 - flow_label_gap),  # left of B
      y_lab = if_else(A == "MH", y_A, y_B),
      hjust = if_else(A == "MH", 0, 1)
    )

  base_plot +
    geom_text(
      data = block_data %>% filter(type == "two_lines"),
      aes(x = x_lab, y = y_mid, label = label),
      inherit.aes = FALSE,
      size = block_text_size, fontface = "bold", color = block_text_colour,
      lineheight = 0.9
    ) +
    geom_text(
      data = block_data %>% filter(type == "one_line"),
      aes(x = x_lab, y = y_mid, label = label),
      inherit.aes = FALSE,
      size = block_text_size * 0.75, fontface = "bold", color = block_text_colour
    ) +
    geom_text(
      data = block_data %>% filter(type == "external"),
      aes(x = x_lab, y = y_mid, label = label, hjust = hjust),
      inherit.aes = FALSE,
      size = block_text_size * 0.85, fontface = "bold", color = external_text_colour
    ) +
    geom_text(
      data = flows,
      aes(x = x_lab, y = y_lab, label = label, hjust = hjust),
      inherit.aes = FALSE, vjust = 0.5,
      size = flow_text_size, fontface = "bold", color = flow_text_colour
    ) +
    scale_x_discrete(
      limits = c("A", "B"),
      labels = definition_labels,
      expand = c(0.25, 0.1)   # lateral margin for external labels
    ) +
    scale_fill_manual(values = status_colours, name = "Metabolic status",
                      breaks = c("MH", "MUH")) +
    scale_y_continuous(breaks = seq(0, 100, by = 20),
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, 100), clip = "off") +
    facet_wrap(~ Panel_label, strip.position = "bottom") +
    labs(
      x   = NULL,
      y   = if (show_y_axis) "Participants (%)" else NULL,
      tag = panel_tag
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x        = element_text(size = 12, face = "bold", color = "gray20"),
      axis.text.y        = if (show_y_axis) element_text(size = 10, color = "gray20") else element_blank(),
      axis.title.y       = if (show_y_axis) element_text(size = 12, angle = 90, margin = margin(r = 8)) else element_blank(),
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
      plot.margin        = margin(t = top_margin, r = 10, b = 8, l = 10)
    )
}

# -- Panels a-d ---------------------------------------------------------------

panels <- lapply(seq_along(panel_order), function(i) {
  nm <- panel_order[i]
  make_alluvial(
    cel           = cells[[nm]],
    stratum_label = nm,
    panel_tag     = panel_tags[i],
    show_y_axis   = (i == 1)
  )
})
names(panels) <- panel_order

# -- Composite Figure 1: four panels in one row, single legend at the bottom --

figure_1 <- wrap_plots(panels, nrow = 1) +
  plot_layout(guides = "collect") &
  theme(
    legend.position    = "bottom",
    legend.title       = element_text(face = "bold", size = 14),
    legend.text        = element_text(size = 12),
    legend.key.size    = grid::unit(1.6, "lines"),
    legend.key.spacing = grid::unit(0.6, "lines"),   # requires ggplot2 >= 3.5.0
    legend.margin      = margin(t = 6, b = 4)
  )

# Text sizes are absolute (points); the relative size of the text depends on
# the dimensions of the graphics device.
# suppressWarnings: same expected ggalluvial message when drawing.
suppressWarnings(print(figure_1))

# =============================================================================
# CONSOLE SUMMARIES (numbers reported in the Results)
# =============================================================================

options(width = 200)   # wider console so that tables are not split

fmt_n  <- function(x) formatC(x, format = "d", big.mark = ",")
fmt_np <- function(n, N) paste0(fmt_n(n), " (",
                                formatC(100 * n / N, format = "f", digits = 1), "%)")

# p values in journal format: two significant figures (at most four decimal
# places), or "<0.0001".
fmt_p_journal <- function(p) {
  ifelse(is.na(p), NA_character_,
  ifelse(p < 0.0001, "<0.0001",
  ifelse(p < 0.001,  sprintf("%.4f", p),
  ifelse(p < 0.01,   sprintf("%.4f", signif(p, 2)),
  ifelse(p < 0.1,    sprintf("%.3f", signif(p, 2)),
                     sprintf("%.2f", signif(p, 2)))))))
}

# Exact p value in scientific notation from log10(p). The log scale is used
# because, with n ~ 95,000, p values are too small to be represented directly
# (R would return 0 or "< 2.2e-16").
fmt_p_scientific <- function(log10p) {
  vapply(log10p, function(l) {
    if (is.na(l)) return(NA_character_)
    if (l > -4) return(formatC(10^l, format = "g", digits = 3))
    expo <- floor(l)
    mant <- 10^(l - expo)
    if (mant >= 9.995) { mant <- 1; expo <- expo + 1 }
    sprintf("%.2fe%d", mant, expo)
  }, character(1))
}

# Cohen's kappa with 95% CI. Asymptotic variance of Fleiss, Cohen, and
# Everitt (1969) for the CI; z test with the standard error under H0
# (kappa = 0) for the p value.
cohen_kappa <- function(tab) {
  n  <- sum(tab)
  p  <- tab / n
  pr <- rowSums(p)          # Definition A margins
  pc <- colSums(p)          # Definition B margins
  po <- sum(diag(p))
  pe <- sum(pr * pc)
  k  <- (po - pe) / (1 - pe)
  m  <- nrow(tab)

  t1 <- 0
  for (i in seq_len(m)) {
    t1 <- t1 + p[i, i] * (1 - (pr[i] + pc[i]) * (1 - k))^2
  }
  t2 <- 0
  for (i in seq_len(m)) for (j in seq_len(m)) {
    if (i != j) t2 <- t2 + p[i, j] * (pc[i] + pr[j])^2
  }
  t2 <- t2 * (1 - k)^2
  t3 <- (k - pe * (1 - k))^2
  se <- sqrt((t1 + t2 - t3) / (n * (1 - pe)^2))

  se0    <- sqrt((pe + pe^2 - sum(pr * pc * (pr + pc))) / (n * (1 - pe)^2))
  z      <- k / se0
  log10p <- (log(2) + pnorm(abs(z), lower.tail = FALSE, log.p = TRUE)) / log(10)
  log10p <- min(log10p, 0)

  list(kappa = k, se = se, lo = k - 1.96 * se, hi = k + 1.96 * se,
       z = z, log10p = log10p, po = po)
}

# McNemar's test: chi-square with continuity correction (mcnemar.test
# default). The statistic is taken from mcnemar.test and the p value is
# recomputed on the log scale.
mcnemar_log <- function(tab) {
  mt     <- mcnemar.test(tab, correct = TRUE)
  chi2   <- unname(mt$statistic)
  df     <- unname(mt$parameter)
  log10p <- pchisq(chi2, df = df, lower.tail = FALSE, log.p = TRUE) / log(10)
  list(chi2 = chi2, df = df, log10p = log10p)
}

# -- Agreement statistics by stratum ------------------------------------------

agreement <- bind_rows(lapply(panel_order, function(nm) {
  cel <- cells[[nm]]
  N   <- cel$N[1]
  g   <- function(a, b) cel$n[cel$A == a & cel$B == b]

  # Rows = Definition A, columns = Definition B
  tab <- matrix(c(g("MH", "MH"),  g("MH", "MUH"),
                  g("MUH", "MH"), g("MUH", "MUH")),
                nrow = 2, byrow = TRUE,
                dimnames = list(A = c("MH", "MUH"), B = c("MH", "MUH")))

  kp <- cohen_kappa(tab)
  mc <- mcnemar_log(tab)

  tibble(
    Stratum        = nm,
    N              = N,
    A_MH_n         = sum(tab["MH", ]),
    A_MUH_n        = sum(tab["MUH", ]),
    B_MH_n         = sum(tab[, "MH"]),
    B_MUH_n        = sum(tab[, "MUH"]),
    Both_MH        = tab["MH", "MH"],
    A_MH_to_B_MUH  = tab["MH", "MUH"],
    A_MUH_to_B_MH  = tab["MUH", "MH"],
    Both_MUH       = tab["MUH", "MUH"],
    Concordant_n   = tab["MH", "MH"] + tab["MUH", "MUH"],
    Discordant_n   = tab["MH", "MUH"] + tab["MUH", "MH"],
    Diff_MH_pp     = 100 * (sum(tab[, "MH"]) - sum(tab["MH", ])) / N,
    Kappa          = kp$kappa,
    Kappa_lo       = kp$lo,
    Kappa_hi       = kp$hi,
    Kappa_z        = kp$z,
    Kappa_log10p   = kp$log10p,
    McNemar_chi2   = mc$chi2,
    McNemar_df     = mc$df,
    McNemar_log10p = mc$log10p
  )
}))

# Internal check: the four cells must add up to the stratum size.
stopifnot(with(agreement, Both_MH + A_MH_to_B_MUH + A_MUH_to_B_MH + Both_MUH == N))

# -- Prevalence of MH/MUH by definition and BMI category ----------------------

prevalence_summary <- agreement %>%
  transmute(
    Stratum,
    N_txt    = fmt_n(N),
    defA_MH  = fmt_np(A_MH_n,  N),
    defA_MUH = fmt_np(A_MUH_n, N),
    defB_MH  = fmt_np(B_MH_n,  N),
    defB_MUH = fmt_np(B_MUH_n, N),
    `Diff MH (B-A), pp` = formatC(Diff_MH_pp, format = "f", digits = 1)
  ) %>%
  rename(N = N_txt)

cat("\n=== Prevalence of MH/MUH by definition and BMI category (n, % of stratum) ===\n")
print(as.data.frame(prevalence_summary), row.names = FALSE)

# -- 2 x 2 tables --------------------------------------------------------------

cat("\n=== Cross-classification (rows = Definition A, columns = Definition B) ===\n")
for (nm in panel_order) {
  r <- agreement %>% filter(Stratum == nm)
  cat("\n", nm, " (N = ", fmt_n(r$N), ")\n", sep = "")
  tab_print <- matrix(
    fmt_n(c(r$Both_MH, r$A_MH_to_B_MUH, r$A_MUH_to_B_MH, r$Both_MUH)),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("A: MH", "A: MUH"), c("B: MH", "B: MUH"))
  )
  print(noquote(tab_print))
}

# -- Agreement and discordance -----------------------------------------------

reclassification_summary <- agreement %>%
  transmute(
    Stratum,
    N_txt             = fmt_n(N),
    Both_MH           = fmt_np(Both_MH, N),
    A_MH_to_B_MUH     = fmt_np(A_MH_to_B_MUH, N),
    A_MUH_to_B_MH     = fmt_np(A_MUH_to_B_MH, N),
    Both_MUH          = fmt_np(Both_MUH, N),
    Agreement         = fmt_np(Concordant_n, N),
    Discordance_total = fmt_np(Discordant_n, N)
  ) %>%
  rename(N = N_txt)

cat("\n=== Agreement and discordance between definitions (n, % of stratum) ===\n")
print(as.data.frame(reclassification_summary), row.names = FALSE)

# -- Cohen's kappa ---------------------------------------------------------------

kappa_summary <- agreement %>%
  transmute(
    Stratum,
    `Kappa (95% CI)`    = sprintf("%.2f (%.2f-%.2f)", Kappa, Kappa_lo, Kappa_hi),
    `Kappa (3 decimals)` = sprintf("%.3f (%.3f-%.3f)", Kappa, Kappa_lo, Kappa_hi),
    z                   = formatC(Kappa_z, format = "f", digits = 1),
    `p (exact)`         = fmt_p_scientific(Kappa_log10p),
    `p (journal)`       = fmt_p_journal(10^Kappa_log10p)
  )

cat("\n=== Cohen's kappa (95% CI; Fleiss-Cohen-Everitt variance) ===\n")
print(as.data.frame(kappa_summary), row.names = FALSE)

# -- McNemar's test ------------------------------------------------------------

mcnemar_summary <- agreement %>%
  transmute(
    Stratum,
    `Discordant pairs (A MUH->B MH / A MH->B MUH)` =
      paste0(fmt_n(A_MUH_to_B_MH), " / ", fmt_n(A_MH_to_B_MUH)),
    `Chi-square (df)` = paste0(formatC(McNemar_chi2, format = "f", digits = 1),
                               " (", McNemar_df, ")"),
    `p (exact)`       = fmt_p_scientific(McNemar_log10p),
    `p (journal)`     = fmt_p_journal(10^McNemar_log10p)
  )

cat("\n=== McNemar's test (chi-square with continuity correction) ===\n")
print(as.data.frame(mcnemar_summary), row.names = FALSE)

cat("\nNotes:\n",
    "- 'p (exact)' is computed on the log scale to avoid loss of precision;\n",
    "  'p (journal)' gives two significant figures (at most four decimal\n",
    "  places), or <0.0001.\n",
    "- McNemar's test compares the proportion classified as MH under each\n",
    "  definition within the same participants, using only discordant pairs.\n",
    sep = "")
