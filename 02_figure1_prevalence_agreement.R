###############################################################################
# Figure 1. Prevalence and Reclassification of Metabolic Health Phenotypes
#           Under 2 Operational Definitions
#
# Code for: Metabolic Health Definitions and Cardiometabolic Risk
# Stratification in Mexican Adults of the oriGen Project.
#
# Alluvial plots of MH/MUH status under Definition A and Definition B in
# participants with normal weight (A), overweight (B), and obesity (C), and
# in the total population (D).
# Console: prevalence, 2 x 2 tables, agreement, Cohen kappa (95% CI), and
# McNemar test.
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
# RStudio (Export > Save as PDF, cairo_pdf device) at 15.8 x 7.6 in.
###############################################################################

library(dplyr)
library(readr)
library(stringr)
library(tidyr)
library(ggplot2)
library(ggalluvial)
library(patchwork)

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

# 1 = yes; 0 = no; NA = not interpretable
safe_bool <- function(x) {
  y <- normalizar_texto(x)
  case_when(
    y %in% c("TRUE", "VERDADERO", "SI", "1", "YES") ~ 1L,
    y %in% c("FALSE", "FALSO", "NO", "0")           ~ 0L,
    TRUE                                            ~ NA_integer_
  )
}

# Values outside the physiological range -> NA
clip_rango <- function(x, lo, hi) if_else(!is.na(x) & x >= lo & x <= hi, x, NA_real_)

# P values in JAMA format: <.001; 3 decimals if P < .01; otherwise 2
# decimals; no leading zero; >.99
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
    # Glucose is used as a fasting value only after >=8 h of fasting
    GLUCOSA = if_else(!is.na(AYUNO_HORAS) & AYUNO_HORAS >= 8, GLUCOSA_RAW, NA_real_),

    ESTADO_PESO = case_when(
      IMC >= 18.5 & IMC < 25 ~ "Normal weight",
      IMC >= 25   & IMC < 30 ~ "Overweight",
      IMC >= 30              ~ "Obesity",
      TRUE                   ~ NA_character_
    ),

    # -- Definition B (empirically derived): MUH if >=1 of 3 criteria --------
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
      SEXO == "MUJER"  & !is.na(ICC) & ICC >= 0.95 ~ 1L,
      SEXO == "MUJER"  & !is.na(ICC) & ICC <  0.95 ~ 0L,
      SEXO == "HOMBRE" & !is.na(ICC) & ICC >= 1.03 ~ 1L,
      SEXO == "HOMBRE" & !is.na(ICC) & ICC <  1.03 ~ 0L,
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

    # -- Definition A (conventional): MUH if >=2 of 5 criteria -----------------
    defA_cintura = case_when(
      SEXO == "HOMBRE" & !is.na(CINTURA) & CINTURA >= 90 ~ 1L,
      SEXO == "HOMBRE" & !is.na(CINTURA) & CINTURA <  90 ~ 0L,
      SEXO == "MUJER"  & !is.na(CINTURA) & CINTURA >= 80 ~ 1L,
      SEXO == "MUJER"  & !is.na(CINTURA) & CINTURA <  80 ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_tg = case_when(
      (!is.na(TG) & TG >= 150) | med_lipidos_bin == 1L ~ 1L,
      !is.na(TG) | !is.na(med_lipidos_bin)             ~ 0L,
      TRUE ~ NA_integer_
    ),
    defA_hdl = case_when(
      (SEXO == "HOMBRE" & !is.na(HDL) & HDL < 40) |
        (SEXO == "MUJER" & !is.na(HDL) & HDL < 50) |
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
    !is.na(SEXO),
    !is.na(defA_bin),
    !is.na(defB_bin)
  ) %>%
  mutate(ESTADO_PESO = factor(ESTADO_PESO,
                              levels = c("Normal weight", "Overweight", "Obesity")))

cat("\nAnalytic sample, N:", format(nrow(datos), big.mark = ","), "\n")

# == Figure settings ==========================================================

orden_paneles <- c("Normal weight", "Overweight", "Obesity", "Total")

estratos <- list(
  "Normal weight" = datos %>% filter(ESTADO_PESO == "Normal weight"),
  "Overweight"    = datos %>% filter(ESTADO_PESO == "Overweight"),
  "Obesity"       = datos %>% filter(ESTADO_PESO == "Obesity"),
  "Total"         = datos
)

colores_estado       <- c("MH" = "#6ABF69", "MUH" = "#F4A460")
etiquetas_definicion <- c("Definition A", "Definition B")
etiquetas_paneles    <- c("A", "B", "C", "D")

# Placement of each block label according to its height (% of panel)
umbral_dos_lineas <- 9     # inside, on 2 lines
umbral_una_linea  <- 3.5   # inside, on 1 line; smaller -> outside the block

tam_bloque       <- 3.4
tam_flujo        <- 3.2
color_bloques    <- "white"
color_flujos     <- "white"
color_externas   <- "gray20"
separacion_flujo <- 0.02
ancho_bloque     <- 1/4

fmt_pct <- function(x) paste0(formatC(x, format = "f", digits = 1), "%")

# == Cross-classification A x B by stratum ====================================

tabla_celdas <- function(df) {
  N <- nrow(df)
  df %>%
    mutate(
      A = factor(if_else(defA_bin == 0L, "MH", "MUH"), levels = c("MH", "MUH")),
      B = factor(if_else(defB_bin == 0L, "MH", "MUH"), levels = c("MH", "MUH"))
    ) %>%
    count(A, B, name = "n", .drop = FALSE) %>%
    mutate(N = N, pct = 100 * n / N)
}

celdas <- lapply(estratos, tabla_celdas)

# == Alluvial panel ============================================================
# Label positions are taken from layer_data() of the plot.

hacer_alluvial <- function(cel, etiqueta_estrato, etiqueta_panel, mostrar_eje_y) {

  cel <- cel %>% mutate(Panel_label = etiqueta_estrato)

  base_plot <- ggplot(cel, aes(axis1 = A, axis2 = B, y = pct)) +
    geom_alluvium(aes(fill = A), alpha = 0.6, width = ancho_bloque) +
    geom_stratum(aes(fill = after_stat(stratum)), width = ancho_bloque,
                 color = "white", linewidth = 0.6)

  # Blocks (the warning "Some strata appear at multiple axes" is expected)
  ld_str <- suppressWarnings(layer_data(base_plot, 2)) %>%
    transmute(x, ymin, ymax,
              estado = as.character(stratum),
              alto   = ymax - ymin,
              y_mid  = (ymin + ymax) / 2) %>%
    mutate(
      tipo = case_when(
        alto >= umbral_dos_lineas ~ "dos_lineas",
        alto >= umbral_una_linea  ~ "una_linea",
        TRUE                      ~ "externa"
      ),
      etiqueta = if_else(tipo == "dos_lineas",
                         paste0(estado, "\n", fmt_pct(alto)),
                         paste0(estado, " ", fmt_pct(alto))),
      x_lab = case_when(
        tipo != "externa" ~ x,
        x < 1.5           ~ x - ancho_bloque / 2 - 0.03,
        TRUE              ~ x + ancho_bloque / 2 + 0.03
      ),
      hjust = case_when(tipo != "externa" ~ 0.5, x < 1.5 ~ 1, TRUE ~ 0)
    )

  # Discordant flows: % next to the origin block (A MH -> B MUH) or the
  # destination block (A MUH -> B MH)
  flujos <- suppressWarnings(layer_data(base_plot, 1)) %>%
    arrange(alluvium, x) %>%
    group_by(alluvium) %>%
    summarise(
      A   = as.character(stratum[x == 1]),
      B   = as.character(stratum[x == 2]),
      y_A = (ymin[x == 1] + ymax[x == 1]) / 2,
      y_B = (ymin[x == 2] + ymax[x == 2]) / 2,
      pct = ymax[x == 1] - ymin[x == 1],
      .groups = "drop"
    ) %>%
    filter(A != B, pct > 0) %>%
    mutate(
      etiqueta = fmt_pct(pct),
      x_lab = if_else(A == "MH", 1 + ancho_bloque / 2 + separacion_flujo,
                                 2 - ancho_bloque / 2 - separacion_flujo),
      y_lab = if_else(A == "MH", y_A, y_B),
      hjust = if_else(A == "MH", 0, 1)
    )

  base_plot +
    geom_text(data = ld_str %>% filter(tipo == "dos_lineas"),
              aes(x = x_lab, y = y_mid, label = etiqueta), inherit.aes = FALSE,
              size = tam_bloque, fontface = "bold", color = color_bloques,
              lineheight = 0.9) +
    geom_text(data = ld_str %>% filter(tipo == "una_linea"),
              aes(x = x_lab, y = y_mid, label = etiqueta), inherit.aes = FALSE,
              size = tam_bloque * 0.75, fontface = "bold", color = color_bloques) +
    geom_text(data = ld_str %>% filter(tipo == "externa"),
              aes(x = x_lab, y = y_mid, label = etiqueta, hjust = hjust),
              inherit.aes = FALSE,
              size = tam_bloque * 0.85, fontface = "bold", color = color_externas) +
    geom_text(data = flujos,
              aes(x = x_lab, y = y_lab, label = etiqueta, hjust = hjust),
              inherit.aes = FALSE, vjust = 0.5,
              size = tam_flujo, fontface = "bold", color = color_flujos) +
    scale_x_discrete(limits = c("A", "B"), labels = etiquetas_definicion,
                     expand = c(0.25, 0.1)) +
    scale_fill_manual(values = colores_estado, name = "Metabolic status",
                      breaks = c("MH", "MUH")) +
    scale_y_continuous(breaks = seq(0, 100, by = 20),
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, 100), clip = "off") +
    facet_wrap(~ Panel_label, strip.position = "bottom") +
    labs(x = NULL,
         y = if (mostrar_eje_y) "Participants, %" else NULL,
         tag = etiqueta_panel) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x        = element_text(size = 12, face = "bold", color = "gray20"),
      axis.text.y        = if (mostrar_eje_y) element_text(size = 10, color = "gray20") else element_blank(),
      axis.title.y       = if (mostrar_eje_y) element_text(size = 12, margin = margin(r = 8)) else element_blank(),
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
      plot.margin        = margin(t = 12, r = 10, b = 8, l = 10)
    )
}

paneles <- lapply(seq_along(orden_paneles), function(i) {
  nm <- orden_paneles[i]
  hacer_alluvial(celdas[[nm]], nm, etiquetas_paneles[i], mostrar_eje_y = (i == 1))
})

figura_1 <- wrap_plots(paneles, nrow = 1) +
  plot_layout(guides = "collect") &
  theme(
    legend.position    = "bottom",
    legend.title       = element_text(face = "bold", size = 14),
    legend.text        = element_text(size = 12),
    legend.key.size    = grid::unit(1.6, "lines"),
    legend.key.spacing = grid::unit(0.6, "lines"),
    legend.margin      = margin(t = 6, b = 4)
  )

suppressWarnings(print(figura_1))

# == Supporting tables (same numbers as the figure) ============================

fmt_np <- function(n, N) paste0(formatC(n, format = "d", big.mark = ","),
                                " (", formatC(100 * n / N, format = "f", digits = 1), ")")

tabla_prevalencia <- bind_rows(lapply(orden_paneles, function(nm) {
  cel <- celdas[[nm]]; N <- cel$N[1]
  tibble(
    Stratum   = nm,
    `No.`     = formatC(N, format = "d", big.mark = ","),
    `A, MH`   = fmt_np(sum(cel$n[cel$A == "MH"]),  N),
    `A, MUH`  = fmt_np(sum(cel$n[cel$A == "MUH"]), N),
    `B, MH`   = fmt_np(sum(cel$n[cel$B == "MH"]),  N),
    `B, MUH`  = fmt_np(sum(cel$n[cel$B == "MUH"]), N)
  )
}))

cat("\n=== Prevalence of MH/MUH by definition and BMI category, No. (%) ===\n")
print(as.data.frame(tabla_prevalencia), row.names = FALSE)

# == Agreement: percentage, Cohen kappa, and McNemar ============================

# Exact P in scientific notation from log10(P) (avoids P = 0 from numerical
# underflow with n ~ 95,000)
fmt_p_cientifico <- function(log10p) {
  vapply(log10p, function(l) {
    if (is.na(l)) return(NA_character_)
    if (l > -4) return(formatC(10^l, format = "g", digits = 3))
    expo <- floor(l)
    mant <- 10^(l - expo)
    if (mant >= 9.995) { mant <- 1; expo <- expo + 1 }
    sprintf("%.2fe%d", mant, expo)
  }, character(1))
}

# Cohen kappa; 95% CI with the asymptotic variance of Fleiss, Cohen, and
# Everitt; P with the standard error under H0 (kappa = 0)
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

  se0    <- sqrt((pe + pe^2 - sum(pr * pc * (pr + pc))) / (n * (1 - pe)^2))
  z      <- k / se0
  log10p <- (log(2) + pnorm(abs(z), lower.tail = FALSE, log.p = TRUE)) / log(10)
  log10p <- min(log10p, 0)

  list(kappa = k, lo = k - 1.96 * se, hi = k + 1.96 * se,
       z = z, log10p = log10p, po = po)
}

# McNemar test with continuity correction; P recomputed on the log scale
mcnemar_log <- function(tab) {
  mt   <- mcnemar.test(tab, correct = TRUE)
  chi2 <- unname(mt$statistic)
  df   <- unname(mt$parameter)
  list(chi2 = chi2, df = df,
       log10p = pchisq(chi2, df = df, lower.tail = FALSE, log.p = TRUE) / log(10))
}

resultados <- bind_rows(lapply(orden_paneles, function(nm) {
  cel <- celdas[[nm]]; N <- cel$N[1]
  g   <- function(a, b) cel$n[cel$A == a & cel$B == b]
  tab <- matrix(c(g("MH", "MH"),  g("MH", "MUH"),
                  g("MUH", "MH"), g("MUH", "MUH")),
                nrow = 2, byrow = TRUE,
                dimnames = list(A = c("MH", "MUH"), B = c("MH", "MUH")))
  kp <- kappa_cohen(tab)
  mc <- mcnemar_log(tab)
  tibble(
    Stratum = nm, N = N,
    Both_MH = tab["MH", "MH"], A_MH_B_MUH = tab["MH", "MUH"],
    A_MUH_B_MH = tab["MUH", "MH"], Both_MUH = tab["MUH", "MUH"],
    A_MH_n = sum(tab["MH", ]), B_MH_n = sum(tab[, "MH"]),
    Kappa = kp$kappa, Kappa_lo = kp$lo, Kappa_hi = kp$hi,
    Kappa_z = kp$z, Kappa_log10p = kp$log10p,
    McNemar_chi2 = mc$chi2, McNemar_df = mc$df, McNemar_log10p = mc$log10p
  )
}))

cat("\n=== 2 x 2 tables (rows = Definition A, columns = Definition B) ===\n")
for (i in seq_len(nrow(resultados))) {
  r <- resultados[i, ]
  cat("\n", r$Stratum, " (N = ", formatC(r$N, format = "d", big.mark = ","), ")\n", sep = "")
  print(noquote(matrix(
    formatC(c(r$Both_MH, r$A_MH_B_MUH, r$A_MUH_B_MH, r$Both_MUH),
            format = "d", big.mark = ","),
    nrow = 2, byrow = TRUE,
    dimnames = list(c("A: MH", "A: MUH"), c("B: MH", "B: MUH"))
  )))
}

tabla_acuerdo <- resultados %>%
  transmute(
    Stratum,
    `No.`               = formatC(N, format = "d", big.mark = ","),
    Agreement           = fmt_np(Both_MH + Both_MUH, N),
    Discordant          = fmt_np(A_MH_B_MUH + A_MUH_B_MH, N),
    `A MUH -> B MH`     = fmt_np(A_MUH_B_MH, N),
    `A MH -> B MUH`     = fmt_np(A_MH_B_MUH, N),
    `MH, A vs B, %`     = paste0(formatC(100 * A_MH_n / N, format = "f", digits = 1), " vs ",
                                 formatC(100 * B_MH_n / N, format = "f", digits = 1)),
    `Diff MH (B - A), pp` = formatC(100 * (B_MH_n - A_MH_n) / N, format = "f", digits = 1)
  )

tabla_kappa <- resultados %>%
  transmute(
    Stratum,
    `Kappa (95% CI)` = sprintf("%.2f (%.2f-%.2f)", Kappa, Kappa_lo, Kappa_hi),
    z                = formatC(Kappa_z, format = "f", digits = 1),
    `P value`        = fmt_p_jama(10^Kappa_log10p),
    `P (exact)`      = fmt_p_cientifico(Kappa_log10p)
  )

tabla_mcnemar <- resultados %>%
  transmute(
    Stratum,
    `Discordant pairs (A MUH->B MH / A MH->B MUH)` =
      paste0(formatC(A_MUH_B_MH, format = "d", big.mark = ","), " / ",
             formatC(A_MH_B_MUH, format = "d", big.mark = ",")),
    `Chi-square (df)` = paste0(formatC(McNemar_chi2, format = "f", digits = 1),
                               " (", McNemar_df, ")"),
    `P value`         = fmt_p_jama(10^McNemar_log10p),
    `P (exact)`       = fmt_p_cientifico(McNemar_log10p)
  )

cat("\n=== Agreement and discordance by stratum, No. (%) ===\n")
print(as.data.frame(tabla_acuerdo), row.names = FALSE)

cat("\n=== Cohen kappa (95% CI) ===\n")
print(as.data.frame(tabla_kappa), row.names = FALSE)

cat("\n=== McNemar test (continuity correction) ===\n")
print(as.data.frame(tabla_mcnemar), row.names = FALSE)
