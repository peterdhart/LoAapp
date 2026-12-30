# Interactive Subgroup Reliability & Bland-Altman LoA Analyzer (`LoAapp`)

[![DOI](https://zenodo.org/badge/github/1501000696.svg)](https://doi.org/10.5281/zenodo.25342567)

An open-science **R Shiny + Plotly** dashboard for evaluating continuous method agreement, Limits of Agreement (LoA), proportional bias, and subgroup reliability diagnostics.

* **Live Web Application (No R Required):** [Launch Interactive Dashboard](https://peterhart-loaapp.share.connect.posit.cloud)
* **Archived Software DOI:** [https://doi.org/10.5281/zenodo.25342567](https://doi.org/10.5281/zenodo.25342567)
* **Source Code Repository:** https://github.com/peterdhart/LoAapp
* **Companion Categorical Tool (`CatAgreeApp`):** https://peterhart-catagreeapp.share.connect.posit.cloud

---

## Overview & Key Features

Standard Bland-Altman analyses often mask systematic offset shifts or heteroscedastic error occurring within specific clinical, demographic, or contextual subgroups. This tool automates subgroup agreement diagnostics in real time:

1. **Dynamic Subgroup Slicing:** Automatically detects categorical moderators (multi-select dropdowns + color-coded scatter points) and continuous moderators (double-ended range sliders) from any uploaded CSV file.
2. **Limits of Agreement & Concordance:** Computes Mean Bias with exact $t$-based 95% CIs, 95% LoA (`[LL, UL]`), Bland & Altman (1986) 95% Margin of Error (`LoA ME`) with shaded confidence bands, percentage within LoA, Repeatability Coefficient (`RC`), and Lin's Concordance Correlation Coefficient (`CCC`) with exact Fisher-$Z$ 95% CIs.
3. **Proportional Bias & Sample Size Guardrails:** Automatically runs an Ordinary Least Squares (OLS) regression of differences on means (`M1 - M2 ~ (M1 + M2)/2`) and alerts users when proportional bias ($p < .05$) or small subgroup sample sizes ($n < 20$) occur.
4. **Consistency & Absolute Reliability:** Computes two-way ANOVA decompositions for `ICC(3,1)` and `ICC(2,1)` with exact McGraw & Wong (1996) $F$-distribution 95% CIs, alongside `SEM`, Minimal Detectable Change (`MDC95`), and `CV%`.
5. **Optional Scale Psychometrics:** Selecting two or more raw scale items dynamically displays Cronbach's $\alpha$ and the percentage of variance explained by the first principal factor.
6. **Batch Subgroup Table (Table 1) & 300-DPI Export:** Generates a side-by-side comparison table across all levels of any selected categorical subgroup and exports publication-ready 300-DPI PNG figures and CSV summary tables.

---

## How to Run Locally in RStudio (Recommended for Sensitive Clinical Data)

Researchers analyzing confidential or HIPAA-protected datasets can run the entire dashboard locally on their own machine with zero data transmission using base R and two packages (`shiny` and `plotly`):

```r
# 1. One-time package installation
install.packages(c("shiny", "plotly"))

# 2. Launch directly from GitHub on your local desktop
shiny::runGitHub("LoAapp", "peterdhart")
```
**Alternative Offline Launch (For Firewalled Workstations):**
1. Click the green **Code** button at the top of this repository and select **Download ZIP** (or download the archived release from Zenodo).
2. Unzip the folder, open `app.R` in RStudio, and click **Run App** (or run `shiny::runApp("path/to/folder")`).

---

## Shared Practice Dataset (`perceived_anxiety_practice_data.csv`)

A simulated cross-app dataset ($N = 360$, 25 variables) is included in this repository so researchers and students can test both **`LoAapp`** and **`CatAgreeApp`** using a single unified file:

* **Demographic & Contextual Moderators:** `Sex` (`Female`, `Male`), `Age` (18–75 years), `Shift_Schedule` (`Day Shift`, `Night/Rotating`), `Clinical_Setting` (`Primary Care`, `Outpatient Clinic`, `Telehealth`), `Sleep_Quality` (`Good`, `Fair`, `Poor`), and `Exercise_Min_Wk` (0–420 min/week).
* **Scale Items & Continuous Measures (`LoAapp`):** Map `Anxiety_EMA_Cont` vs. `Anxiety_Ref_Cont` (0–40 scale) to uncover systematic upward bias in `Night/Rotating` shift workers and widened Limits of Agreement in `Telehealth` evaluations, and optionally select `Anx_Item1`–`Anx_Item8` (0–5 Likert items summing to `Anxiety_Ref_Cont`) to evaluate subgroup Cronbach's $\alpha$ and unidimensionality.
* **Pairwise Categorical Classifications (`CatAgreeApp`, 2-Rater Mode):** Map either `Anxiety_EMA_Binary` vs. `Anxiety_Ref_Binary` (`High Anxiety` vs. `Low Anxiety`, $2 \times 2$) or `Anxiety_EMA_Stage3` vs. `Anxiety_Ref_Stage3` (`1: Low`, `2: Moderate`, `3: High`, $3 \times 3$).
* **Multi-Rater Panel Ratings (`CatAgreeApp`, 3+ Rater Mode):** Map `Panel_Rater_1` through `Panel_Rater_4` (includes realistic missing ratings in Raters 3 and 4 alongside upward severity drift by `Panel_Rater_4` in `Telehealth` and `Poor` sleep subgroups).

## Data Privacy Notice

* **Local Execution:** When launched via `shiny::runGitHub()` or downloaded locally, all calculations execute 100% on your local computer; no data ever leaves your machine.
* **Cloud Web App:** When using the hosted Posit Connect Cloud web link, uploaded CSV files are processed strictly in temporary session memory (RAM) while your browser tab is active and are permanently discarded as soon as the session closes. No user data are logged or stored on disk.

---

## Citation

If you use this software in your research, please cite both the companion methodological paper and the Zenodo software archive:

* **Methodological Paper:** Hart, P. D. (2026). *Interactive subgroup reliability and Bland-Altman Limits of Agreement analysis*. Research in Psychology and Behavioral Sciences.
* **Software:** Hart, P. D. (2026). *LoAapp: Interactive Subgroup Reliability & Bland-Altman LoA Analyzer* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25342567
* **Companion Categorical Software (`CatAgreeApp`):** Hart, P. D. (2026). *CatAgreeApp: Interactive Categorical Agreement & 2-Way Mosaic Analyzer* (Version 1.1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25348445
