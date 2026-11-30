# Metabolic health definitions in Mexican adults: analysis code

R code for all analyses in:

> Ruiz-Ballesteros AI, Martinez JA, Kuri-Morales P, et al. Metabolic Health Definitions and Cardiometabolic Risk Stratification in Mexican Adults of the oriGen Project. *JAMA Network Open*. [year;volume(issue):e-number]. doi:[pending]

## Overview

The scripts compare 2 operational definitions of metabolic health in adults from the oriGen Project (Mexico):

- **Definition A**: harmonized metabolic syndrome criteria with Latin American waist circumference cutoffs; metabolically unhealthy (MUH) = 2 or more of 5 components.
- **Definition B**: empirically derived definition of Zembic et al; MUH = 1 or more of 3 components (self-reported diabetes, systolic blood pressure >=130 mm Hg or antihypertensive treatment, and waist-to-hip ratio >=0.95 in women or >=1.03 in men).

The analyses cover participant characteristics, agreement between definitions, the contribution of each criterion, discrimination of prevalent cardiovascular disease (CVD), fatty liver disease (FLD), and chronic kidney disease (CKD) by 27 cardiometabolic indices and by both definitions, and phenotype-dependent associations of the indices with the outcomes.

## Data

Individual participant data are **not included** in this repository. The data were obtained from the oriGen Project (data release of July 2026) and are not publicly available. Deidentified data may be made available upon request to the oriGen Project, subject to approval of a research proposal in accordance with the oriGen data sharing policy:

- Requests: origen.research@servicios.tecsalud.mx
- Data access forms: https://tec.mx/en/research/origen-project/Researchers

## Scripts

Each script is self-contained: it reads the oriGen questionnaire file, applies the same data cleaning and analytic population, and produces one or more elements of the article. Scripts can be run independently and in any order.

| Script | Output |
|---|---|
| `01_table1_characteristics.R` | Table 1. Participant characteristics overall and by metabolic health status under 2 operational definitions |
| `02_figure1_prevalence_agreement.R` | Figure 1. Prevalence and reclassification of metabolic health phenotypes under 2 operational definitions |
| `03_figure2_criterion_contribution.R` | Figure 2. Relative contribution and associations of individual metabolic health criteria with cardiometabolic outcomes |
| `04_figure3_auc_indices.R` | Figure 3. Discrimination of cardiometabolic outcomes by cardiometabolic indices across BMI categories |
| `05_figure4_etable4_fld_index_gradients.R` | Figure 4. Predicted probability of FLD across adiposity indices and metabolic health phenotypes; eTable 4. Phenotype-dependent modification of the association between each index and the outcomes |
| `06_efigure1_participant_flow.R` | eFigure 1. Participant flow (numbers for the diagram) |
| `07_etable2_individual_diseases.R` | eTable 2. Prevalence of individual diseases included in the composite outcomes |
| `08_etable3_by_sex_age.R` | eTable 3. Participant characteristics by sex and age group |
| `09_efigure2_abnormal_components.R` | eFigure 2. Combinations of abnormal components under the 2 metabolic health definitions |
| `10_efigure3_auc_definitions_bmi.R` | eFigure 3. Discrimination of cardiometabolic outcomes by metabolic health definitions across BMI categories |

Formulas and references for the cardiometabolic indices are provided in eTable 1 in Supplement 1 of the article.

## How to run

1. Obtain the oriGen questionnaire data file through the oriGen Project (see *Data*).
2. In each script, set `data_path` to the location of the file:
   ```r
   data_path <- "path/to/questionnaire_data.tsv"
   ```
3. Run the script. Tables are printed to the console and figures to the graphics device; no files are written.

`05_figure4_etable4_fld_index_gradients.R` fits models for 26 indices x 3 outcomes x 2 definitions and may take several minutes.

Figures were exported from RStudio (Export > Save as PDF, cairo_pdf device); the export size is given in the header of each figure script.

## Requirements

- R version 4.5.3
- Packages: `dplyr`, `readr`, `stringr`, `tidyr`, `tibble`, `ggplot2` (>=3.5.0), `ggalluvial`, `patchwork`, `pROC`, `ggrepel`, `emmeans`

```r
install.packages(c("dplyr", "readr", "stringr", "tidyr", "tibble", "ggplot2",
                   "ggalluvial", "patchwork", "pROC", "ggrepel", "emmeans"))
```

## Citation

If you use this code, please cite the article above.

## License

This code is released under the MIT License (see `LICENSE`).

## Contact

Questions about the code: Adolfo Ruiz (adolfo.ruba@tec.mx).
