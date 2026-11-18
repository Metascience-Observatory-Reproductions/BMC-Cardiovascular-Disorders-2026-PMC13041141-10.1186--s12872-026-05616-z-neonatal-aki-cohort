# Reproducing data in "Modifiable risk factors in type 1 cardiorenal syndrome in children with congenital heart disease: a retrospective cohort study" with a random number generator

**Summary**

- All 124 rows of the paper's patient-level supplementary dataset (Supplementary Material 2, a CSV listing 74 neonates with AKI and 50 controls) are reproduced by one R program: `set.seed(2025)` followed by `rnorm()` and uniform draws, taken in column order from a single stream with no gaps.
- 620 of 620 numeric cells (Age_days, Gestational_age_weeks, Birth_weight_g, ICU_days, Hospital_days) are equal to the generator's output at the printed precision, using group-specific means and SDs. A further 322 binary and categorical cells (Sex, Mortality_ICU in the AKI group, Sepsis) agree with the same stream, with thresholds that were fitted to the data. That is 942 of 942 cells in total.
- The paper presents the file as patient data from a retrospective cohort ("de-identified patient-level data", Supplementary Material 1) and says nothing about simulated or generated values.
- The file does not match the paper's own Tables 1 and 2: medians, interquartile ranges, counts and most p-values differ (Supporting observations 2 to 4).

## Paper

Amanzholova A, Morenko M, Ashim K, Nigmatullina N, Baigalkanova A, Jaulybayeva E, Bekishev B. "Modifiable risk factors in type 1 cardiorenal syndrome in children with congenital heart disease: a retrospective cohort study". *BMC Cardiovascular Disorders* 26, article 277 (2026). DOI: [10.1186/s12872-026-05616-z](https://doi.org/10.1186/s12872-026-05616-z). Europe PMC: [PMC13041141](https://europepmc.org/article/PMC/PMC13041141).

## Dataset

`12872_2026_5616_MOESM2_ESM.csv` (Supplementary Material 2) has 124 rows and ten columns: `Patient_ID` (P001 to P124), `Group` (AKI or Control), `Age_days`, `Gestational_age_weeks`, `Birth_weight_g`, `Sex`, `ICU_days`, `Hospital_days`, `Mortality_ICU`, `Sepsis`. The sheet lists the 50 controls (P075 to P124) first, then the 74 AKI patients (P001 to P074). It is copied here unchanged as `BMC-Cardiovascular-Disorders-2026-PMC13041141-10.1186--s12872-026-05616-z-neonatal-aki-cohort.csv`.

What the paper says about these values:

- Methods: "A retrospective cohort study was conducted at the Pediatric Cardiac Intensive Care Unit of UMC “Heart Center,” Astana, Kazakhstan (January 2023–July 2024)."
- Results: "The study included 124 neonates: 74 with acute kidney injury (AKI, main group) and 50 without AKI (control group). All neonates who met the inclusion and exclusion criteria were consecutively enrolled as they were admitted for corrective cardiac surgery between January 2023 and July 2024."
- Supplementary Material 1 (a Word file, its only content): "Supplementary Table S1. Dataset of the study cohort (n=124 neonates) This table presents de-identified patient-level data used for sensitivity analyses."
- Data availability: "All data generated or analysed during this study are included in this published article."
- The article's text and tables contain no mention of simulated, synthetic or randomly generated values.

## Finding

One R program reproduces every cell of the file. Each group's values are drawn together, AKI first, then controls; the program draws the columns in this order:

```r
set.seed(2025)
n1 <- 74; n2 <- 50                                   # AKI, Control
age  <- c(floor(rnorm(n1, 10, 3)),            floor(rnorm(n2, 12, 3)))
ga   <- c(round(rnorm(n1, 38, 1.2), 1),       round(rnorm(n2, 39, 1), 1))
bw   <- c(round(rnorm(n1, 3000, 400)),        pmin(4500, round(rnorm(n2, 3445, 450))))
sex  <- c(sample(c("Male","Female"), n1, replace = TRUE, prob = c(0.68, 0.32)),
          sample(c("Male","Female"), n2, replace = TRUE, prob = c(0.42, 0.58)))
icu  <- c(pmax(1, floor(rnorm(n1, 30, 12))),  pmax(1, floor(rnorm(n2, 2.5, 1.5))))
hos  <- c(round(rnorm(n1, 34, 14)),           pmax(5, floor(rnorm(n2, 24, 10))))
mort <- c(rbinom(n1, 1, 0.33), rep(0, n2))           # control mortality: constant 0, no draws
seps <- c(rbinom(n1, 1, 0.25), rbinom(n2, 1, 0.10))
```

- **Distributions.** Every numeric column is a normal draw with a group-specific mean and SD (for example Age_days 10 ± 3 for AKI and 12 ± 3 for controls; Birth_weight_g 3000 ± 400 and 3445 ± 450). The printed value is `round()` of the draw (Gestational_age_weeks to one decimal, Birth_weight_g and AKI Hospital_days to integers) or `floor()` of it (Age_days, ICU_days, control Hospital_days).
- **Bounds.** Ten cells equal a lower or upper bound that the draw went past: ICU_days at 1 (7 cells), Hospital_days at 5 (2 cells), Birth_weight_g at 4500 (1 cell). Their generated values lie outside the bound, and the printed value is the bound.
- **Stream.** The blocks follow each other with no gap, 1,562 uniform draws in all (Technical notes). The screen found four columns (eight blocks, 493 values); the other columns were found by extending the same stream.
- **Binary columns.** Each takes one uniform per cell and compares it with a cut-point. The cut-points are only known to lie in an interval (Supporting observation 5); 0.68, 0.58, 0.67, 0.75 and 0.90 are round values inside those intervals.
- **Not stated in the paper.** The paper never says that any value was simulated or drawn from a generator.

Run `python replay.py`; it prints (last line):

```
942 of 942 cells reproduced by R set.seed(2025) (Mersenne Twister; rnorm and uniform draws)
```

`Rscript replay.R` prints `942 of 942 cells reproduced in R by set.seed(2025); rnorm, sample and rbinom`.

## Published vs generated values

First and last three rows of each group; the other rows, with unrounded generated values and differences, are in `compare.csv`. Generated values are rounded or floored as described above.

<table>
<tr><th rowspan="2">Patient_ID</th><th rowspan="2">Group</th><th colspan="2">Age_days</th><th colspan="2">Gestational_age_weeks</th><th colspan="2">Birth_weight_g</th><th colspan="2">ICU_days</th><th colspan="2">Hospital_days</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>P075</td><td>Control</td><td>10</td><td>10</td><td>39.3</td><td>39.3</td><td>3416</td><td>3416</td><td>1</td><td>1</td><td>26</td><td>26</td></tr>
<tr><td>P076</td><td>Control</td><td>14</td><td>14</td><td>39.1</td><td>39.1</td><td>3214</td><td>3214</td><td>2</td><td>2</td><td>35</td><td>35</td></tr>
<tr><td>P077</td><td>Control</td><td>10</td><td>10</td><td>38.8</td><td>38.8</td><td>3732</td><td>3732</td><td>2</td><td>2</td><td>30</td><td>30</td></tr>
<tr><td>P122</td><td>Control</td><td>9</td><td>9</td><td>38.6</td><td>38.6</td><td>3649</td><td>3649</td><td>3</td><td>3</td><td>15</td><td>15</td></tr>
<tr><td>P123</td><td>Control</td><td>10</td><td>10</td><td>39.8</td><td>39.8</td><td>3541</td><td>3541</td><td>3</td><td>3</td><td>5</td><td>5</td></tr>
<tr><td>P124</td><td>Control</td><td>7</td><td>7</td><td>39.5</td><td>39.5</td><td>3308</td><td>3308</td><td>1</td><td>1</td><td>13</td><td>13</td></tr>
<tr><td>P001</td><td>AKI</td><td>11</td><td>11</td><td>38.3</td><td>38.3</td><td>2274</td><td>2274</td><td>45</td><td>45</td><td>48</td><td>48</td></tr>
<tr><td>P002</td><td>AKI</td><td>10</td><td>10</td><td>37.9</td><td>37.9</td><td>3754</td><td>3754</td><td>21</td><td>21</td><td>49</td><td>49</td></tr>
<tr><td>P003</td><td>AKI</td><td>12</td><td>12</td><td>36.3</td><td>36.3</td><td>3276</td><td>3276</td><td>14</td><td>14</td><td>27</td><td>27</td></tr>
<tr><td>P072</td><td>AKI</td><td>7</td><td>7</td><td>38.5</td><td>38.5</td><td>3721</td><td>3721</td><td>20</td><td>20</td><td>30</td><td>30</td></tr>
<tr><td>P073</td><td>AKI</td><td>7</td><td>7</td><td>39.5</td><td>39.5</td><td>3426</td><td>3426</td><td>14</td><td>14</td><td>30</td><td>30</td></tr>
<tr><td>P074</td><td>AKI</td><td>3</td><td>3</td><td>39.6</td><td>39.6</td><td>3238</td><td>3238</td><td>17</td><td>17</td><td>24</td><td>24</td></tr>
</table>

Sex, Mortality_ICU and Sepsis are in `compare.csv` with the uniform draw (`_draw` columns) that decides each cell.

## Supporting observations (`python checks.py`)

1. **No gaps in the stream.** The 15 blocks run from position 0 to 1,561 with no unexplained draws. Control Mortality_ICU (50 zeros) takes none.
2. **Table 1 does not match the file.** Gestational age, AKI: Table 1 38.0 [36.0–39.0], file 38.2 [37.2–39.1]; controls 39.0 [37.0–40.0] vs 39.0 [38.4–39.6]. Birth weight, AKI: 3000 [2900–3500] vs 3042 [2731–3350]; controls 3445 [2900–3843.5] vs 3438 [3152–3645]. ICU days, AKI: 29.5 [14.0–46.0] vs 29.0 [20.0–38.0]; controls 2.0 [1.0–5.0] vs 2.0 [1.2–3.0]. Hospital days, AKI: 34.0 [18.8–56.3] vs 34.5 [22.5–46.5]; controls 23.5 [11.3–35.5] vs 22.5 [15.2–30.0]. For gestational age, birth weight and hospital stay the paper prints p = 0.019, 0.047 and 0.004; a Mann-Whitney test on the file gives 9.9e-05, 2.6e-06 and 3.3e-06 (for ICU days both are below 0.001).
3. **Age at surgery.** The paper gives "The median age at surgery was 10 (6–15) days" and a range of 2–27 days; the file has median 10, IQR 8–12, range 2–18 (n = 124).
4. **Table 2 does not match the file.** Male sex: table 49 (68.1%) and 21 (42.0%), file 52/74 and 23/50. Sepsis: 17 and 5, file 18/74 and 5/50. Mortality in ICU: 24 (33.3%) and 0, file 24/74 and 0/50. The table's percentages use a denominator of 72 for the AKI group (49/72 = 68.1%), while the paper and the file give 74.
5. **Binary cut-points.** One cut-point separates every cell: Sex AKI (Male if u < t), t in (0.6727, 0.6891]; Sex Control (Female if u < t), (0.5679, 0.5984]; Mortality_ICU AKI (1 if u ≥ t), (0.6619, 0.6982]; Sepsis AKI, (0.7432, 0.7712]; Sepsis Control, (0.8003, 0.9428]. The chance that random labels with these splits would be separated perfectly by one cut-point is 5.5e-19, 1.9e-14, 1.1e-19, 2.8e-17 and 9.4e-07 respectively.
6. **Rank correlations.** Gestational age and birth weight (AKI): rho +0.04; ICU days and hospital days: rho −0.04.
7. **ICU longer than hospital stay.** In 26 of 124 rows, all in the AKI group, ICU_days exceeds Hospital_days. Mortality_ICU = 1 appears in 24 rows with a printed Hospital_days; the file has no discharge column.

## Not explained

- **Control Mortality_ICU** (50 zeros) takes no draws; it may be set by rule or by the data. It is not claimed as reproduced.
- **Patient_ID and Group** are sequential labels and are not tested against the generator.
- **Fitted thresholds.** The 322 binary cells are matched with one cut-point per block, chosen from the data, so only their intervals are known (observation 5). The means and SDs of the numeric blocks are also read off the data, but each of those blocks has two parameters for 50 to 74 printed values.
- **Bounds.** The lower bounds 1 and 5 and the cap 4500 are the roundest values consistent with the data. Their exact form (for example `pmax`) is an assumption.
- **Tables 1 and 2 versus the file** (observations 2 to 4): the tables may come from a larger or different dataset than the CSV. Nothing in the article says so.

## Open checks

- Whether an earlier version of the dataset exists (thesis, preprint, registry extract). None was looked for outside the paper folder.
- Whether the CSV is the dataset the analyses in the paper were run on. Supplementary Material 1 calls it the "study cohort" dataset used for sensitivity analyses, but its summaries do not match Tables 1 and 2.
- The authors' own R code, if they have any.
- Tables 1 to 4 of the article (ventilation days, creatinine, blood pressure and so on) have no patient-level file here and were not re-screened.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## Technical notes

- R's default generator is the Mersenne Twister; `set.seed(2025)` scrambles the seed with 50 steps of an LCG. `replay.py` rebuilds that state, takes raw 32-bit words from NumPy's `MT19937` and scales each by 2^-32 (stream position = index of the 32-bit word).
- `rnorm()` uses inversion and takes two uniforms per value (`u = floor(2^27·u1) + u2`, then `qnorm(u / 2^27)`); `replay.py` implements Wichura's AS241 `qnorm`. Binary draws take one uniform each.
- Stream positions in uniforms: Age_days AKI 0–147, Control 148–247; Gestational_age_weeks 248–395, 396–495; Birth_weight_g 496–643, 644–743; Sex 744–817, 818–867; ICU_days 868–1015, 1016–1115; Hospital_days 1116–1263, 1264–1363; Mortality_ICU (AKI) 1364–1437; Sepsis 1438–1511 (AKI), 1512–1561 (Control).
- The AKI Hospital_days values use `round()`, the control values `floor()`; the other columns use the same rule in both groups.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'Birth_weight_g' | — (R's generator) | R: `set.seed(2025)`, then `rnorm(322, 3000, 400)` | 248–321 | 74 of 74 |
| F1B2 | , column 'Age_days' | — (R's generator) | R: `set.seed(2025)`, then `rnorm(74, 10, 3)` | 0–73 | 74 of 74 |
| F1B3 | , column 'Gestational_age_weeks' | — (R's generator) | R: `set.seed(2025)`, then `rnorm(198, 38, 1.2)` | 124–197 | 74 of 74 |
| F1B4 | , column 'Hospital_days' | — (R's generator) | R: `set.seed(2025)`, then `rnorm(632, 34, 14)` | 558–631 | 74 of 74 |
| F1B5 | , column 'Age_days' | — (R's generator) | R: `set.seed(2025)`, then `rnorm(124, 12, 3)` | 74–123 | 50 of 50 |
| F1B6 | , column 'Gestational_age_weeks' | — (R's generator) | R: `set.seed(2025)`, then `rnorm(248, 39, 1)` | 198–247 | 50 of 50 |
| F1B7 | , column 'Birth_weight_g' | — (R's generator) | R: `set.seed(2025)`, then `rnorm(372, 3445, 450)` | 322–371 | 49 of 49 |
| F1B8 | , column 'Hospital_days' | — (R's generator) | R: `set.seed(2025)`, then `rnorm(682, 24, 10)` | 632–681 | 48 of 48 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `BMC-Cardiovascular-Disorders-2026-PMC13041141-10.1186--s12872-026-05616-z-neonatal-aki-cohort.csv` | Supplementary Material 2, unchanged |
| `replay.py` | regenerates every cell with NumPy only (no R needed); writes `compare.csv` |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks against the paper's Tables 1 and 2 and text; needs `scipy` |
| `compare.csv` | published, generated and difference for every cell |
| `requirements.txt` | `numpy`, `scipy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
