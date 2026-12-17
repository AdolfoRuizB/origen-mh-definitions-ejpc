# Metabolic health definitions in Mexican adults: analysis code

R code for all analyses in:

> Ruiz-Ballesteros AI, Martinez JA, Kuri-Morales P, et al. Metabolic health definitions and cardiometabolic risk stratification in Mexican adults: a cross-sectional analysis of the oriGen project. Submitted to the *European Journal of Preventive Cardiology*.

## Overview

The scripts compare 2 operational definitions of metabolic health in adults from the oriGen Project (Mexico):

- **Definition A**: harmonised metabolic syndrome criteria with Latin American waist circumference cut-offs; metabolically unhealthy (MUH) = 2 or more of 5 components.
- **Definition B**: empirically derived definition of Zembic et al.; MUH = 1 or more of 3 components (self-reported diabetes, systolic blood pressure >=130 mmHg or antihypertensive treatment, and waist-to-hip ratio >=0.95 in women or >=1.03 in men).

The analyses cover participant characteristics, agreement between definitions, the contribution of each criterion, discrimination of prevalent cardiovascular disease (CVD), fatty liver disease (FLD), and chronic kidney disease (CKD) by 27 cardiometabolic indices and by both definitions, and phenotype-dependent associations of the indices with the outcomes.

## Data

Individual participant data are **not included** in this repository. The data were obtained from the oriGen Project (data release of July 2026) and are not publicly available. Deidentified data may be made available upon request to the oriGen Project, subject to approval of a research proposal in accordance with the oriGen data sharing policy:

- Requests: origen.research@servicios.tecsalud.mx
- Data access forms: https://tec.mx/en/research/origen-project/Researchers

## Scripts

Each script is self-contained: it reads the oriGen questionnaire file, applies the same data cleaning and analytical population (N = 94,713), and produces one or more elements of the article. Scripts can be run independently and in any order. Code comments are in Spanish.

| Script | Output |
|---|---|
| `01_table1_characteristics.R` | Table 1. Participant characteristics overall and by metabolic health status under the 2 definitions (laboratory values in mmol/L) |
| `02_figure1_prevalence_agreement.R` | Figure 1. Prevalence and reclassification of metabolic health phenotypes (panels A-D); agreement, Cohen's kappa and McNemar test |
| `03_figure2_criterion_contribution.R` | Figure 2. Relative contribution (A) and associations (B) of individual metabolic health criteria with cardiometabolic outcomes |
| `04_figure3_auc_definitions_bmi.R` | Figure 3. Discrimination of cardiometabolic outcomes by the 2 definitions across BMI categories |
| `05_figure4_auc_indices.R` | Figure 4. Discrimination of cardiometabolic outcomes by cardiometabolic indices across BMI categories |
| `06_figure5_tableS4_fld_index_gradients.R` | Figure 5. Predicted probability of FLD across FMI, WHtR and BRI by metabolic health phenotype (panels A-F); Supplementary Table S4. Phenotype-dependent modification of the association between each index and the outcomes |
| `07_figureS1_participant_flow.R` | Supplementary Figure S1. Participant flow (numbers for the diagram) |
| `08_tableS2_individual_diseases.R` | Supplementary Table S2. Prevalence of individual diseases included in the composite outcomes |
| `09_tableS3_by_sex_age.R` | Supplementary Table S3. Participant characteristics by sex and age group (laboratory values in mmol/L) |
| `10_figureS2_abnormal_components.R` | Supplementary Figure S2. Combinations of abnormal components under the 2 definitions (panels A-B) |

Formulas and references for the cardiometabolic indices are provided in Supplementary Table S1 of the article.

## How to run

1. Obtain the oriGen questionnaire data file through the oriGen Project (see *Data*).
2. In each script, set `ruta_base` to the location of the file:
   ```r
   ruta_base <- "path/to/CUESTIONARIO_oriGen-100k_v1.tsv"
   ```
3. Run the whole script (e.g. *Source* in RStudio). Tables are printed to the console. Figure scripts also save each figure as a vector PDF (cairo_pdf) and a 300 dpi TIFF in a `figures/` folder inside the working directory (created if needed; change `dir_salida` in the export section to use another folder).

`06_figure5_tableS4_fld_index_gradients.R` fits models for 26 indices x 3 outcomes x 2 definitions and may take several minutes.

## Requirements

- R version 4.5.3
- Packages: `dplyr`, `readr`, `stringr`, `tidyr`, `tibble`, `ggplot2` (>=3.5.0), `ggalluvial`, `patchwork`, `pROC`, `ggrepel`, `emmeans`

```r
install.packages(c("dplyr", "readr", "stringr", "tidyr", "tibble", "ggplot2",
                   "ggalluvial", "patchwork", "pROC", "ggrepel", "emmeans"))
```

## Version history

- **v1.0.0** (December 2026): code for all tables and figures of the manuscript (Table 1, Figures 1-5, Supplementary Tables S2-S4, Supplementary Figures S1-S2); figures exported as PDF and 300 dpi TIFF.

## Citation

If you use this code, please cite the article above.

## License

This code is released under the MIT License (see `LICENSE`).

## Contact

Questions about the code: Adolfo Ruiz (adolfo.ruba@tec.mx).
