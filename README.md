# Reproducing data in "Airway microbial and metabolic features associated with ICS therapy in COPD" with a random number generator

**Summary**

- All 371 numeric cells of Supplementary Table S3 ("Alpha per sample": Shannon, Simpson, Pielou, Observed, Chao1, FEV1_percent and CAT for 53 patients) equal the output of one short NumPy program seeded with `np.random.seed(12345)`. The program writes a file that is byte-identical to the published CSV.
- The recipe uses round constants: Shannon is normal with mean 3.0 (ICS) or 3.6 (No-ICS) and SD 0.25; Simpson is 1 minus a uniform draw, capped at 0.95 or 0.98; Pielou is Shannon / ln 20 or ln 25, capped the same way; Observed and Chao1 are random integers; FEV1% and CAT are normal with means 54 / 62 and 16 / 12.
- The paper presents these as per-patient alpha-diversity indices of induced-sputum 16S rRNA sequencing and as clinical measurements. It does not say any values were simulated.
- Supplementary Tables S4 and S5 and the plotted points of Figure 1A and 1B are recomputed exactly from these values. Article Table 2 gives other means for FEV1% and CAT.

## Paper

Lijun Chen, Mei Yang, Qixin Wang, Yan Tang, Hongxia Yu, Xianhui Luo, Xiaochao Du, Haizong Hu. "Airway microbial and metabolic features associated with ICS therapy in COPD". *Frontiers in Pharmacology* 16, 1714879 (2025). DOI: [10.3389/fphar.2025.1714879](https://doi.org/10.3389/fphar.2025.1714879). Europe PMC: [PMC12705548](https://europepmc.org/article/PMC/PMC12705548).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the article at <https://doi.org/10.3389/fphar.2025.1714879> and download its Supplementary Material (`DataSheet1.zip`, also in the PMC Open Access copy, PMC12705548). In the zip, folder `Supplementary material`, open `Table S3 Alpha per sample.csv`: 53 rows (ICS_1 to ICS_40, then NoICS_1 to NoICS_13) and the columns Shannon, Simpson, Pielou, Observed, Chao1, FEV1_percent and CAT (columns C to I, rows 2 to 54). `table_s3_alpha_per_sample.csv` in this repository is a byte-for-byte copy of that file, so you can compare the two directly.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Frontiers-in-Pharmacology-2025-PMC12705548-10.3389--fphar.2025.1714879-sputum-alpha-diversity.git
   cd Frontiers-in-Pharmacology-2025-PMC12705548-10.3389--fphar.2025.1714879-sputum-alpha-diversity
   ```
3. **Install.** Python 3, then:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (what `np.random.seed` sets), whose stream has not changed between NumPy versions. `replay.R` needs only base R.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Shannon       53 of 53 cells reproduced exactly
   Simpson       53 of 53 cells reproduced exactly
   Pielou        53 of 53 cells reproduced exactly
   Observed      53 of 53 cells reproduced exactly
   Chao1         53 of 53 cells reproduced exactly
   FEV1_percent  53 of 53 cells reproduced exactly
   CAT           53 of 53 cells reproduced exactly

   Whole file written with csv.writer is byte-identical to the published Table S3: True

   371 of 371 numeric cells of Table S3 reproduced exactly (NumPy RandomState(12345), one program, 7 columns x 53 rows).
   ```
   Success is the last line `371 of 371 ...` and exit status 0. It writes `compare.csv` with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a Python session with NumPy:
   ```python
   import numpy as np
   rs = np.random.RandomState(12345)
   shannon_ics = rs.normal(3.0, 0.25, 40)
   shannon_no = rs.normal(3.6, 0.25, 13)
   simpson_ics = np.minimum(1 - rs.uniform(0, 0.2, 40), 0.95)
   print(float(shannon_ics[0]), float(shannon_ics[1]), float(shannon_no[0]))
   print(float(simpson_ics[0]), float(simpson_ics[3]))
   ```
   It prints:
   ```
   2.9488230851288217 3.119735834514387 3.0101452981540797
   0.9296766940219575 0.95
   ```
   | printed | published cell in Table S3 |
   |---|---|
   | 2.9488230851288217 | Shannon, ICS_1 (C2) |
   | 3.119735834514387 | Shannon, ICS_2 (C3) |
   | 3.0101452981540797 | Shannon, NoICS_1 (C42) |
   | 0.9296766940219575 | Simpson, ICS_1 (D2) |
   | 0.95 | Simpson, ICS_4 (D5) |
6. **The other language.** `Rscript replay.R` rebuilds NumPy's stream in base R and ends with `371 of 371 numeric cells of Table S3 reproduced exactly in R (NumPy's seed-12345 stream, rebuilt by hand).`

## Dataset

Table S3 is one of six files in the article's Supplementary Material. The paper says:

- Methods (Abstract): "We performed an integrated microbiome–metabolome analysis of induced sputum samples from 53 stable COPD patients (40 ICS users and 13 non-users). Microbial communities were profiled using 16S rRNA sequencing".
- Methods: "Alpha diversity indices (Shannon, Simpson, Pielou, Observed, Chao1) were computed. Group differences were tested using Welch’s t-test and Cohen’s d reported as effect size."
- Methods, with the formulas: "Pielou ’ s evenness index : J = H / ln S where pᵢ represents the relative abundance of species i, and S denotes the total number of observed species."
- Results (Microbiome): "Across all five α-diversity indices (Shannon, Simpson, Pielou’s evenness, Observed richness, and Chao1), ICS users demonstrated significantly lower diversity than non-ICS users (all P < 0.05; Figure 1A ; Supplementary Tables S3, S4 )". It continues: "These findings remained significant after adjustment for FEV1% predicted and CAT score (multivariable linear regression, all adjusted P < 0.05). A summary of the regression model output is provided in Figure 1B ; Supplementary Table S5 ."
- Methods: "Statistical analyses were performed using R (v4.1.3) and GraphPad Prism 9.0."
- Data availability statement: "The data presented in the study are deposited in the Github, https://github.com/Yangmeimeimei/my_research_data."

The Methods, the figure legends and the data availability statement do not mention simulation, random numbers or a seed. The only sentences about randomness are the "200 iterations of balanced-subset PERMANOVA (43 vs. 13 randomly sampled)" and the Random Forest analysis.

## Finding

```python
import csv

import numpy as np

np.random.seed(12345)
N_ICS = 40   # rows ICS_1 to ICS_40
N_NO = 13    # rows NoICS_1 to NoICS_13

# Shannon: normal, mean 3.0 (ICS) and 3.6 (No-ICS), SD 0.25
shannon_ics = np.random.normal(3.0, 0.25, N_ICS)
shannon_no = np.random.normal(3.6, 0.25, N_NO)

# Simpson: 1 minus a uniform draw, capped at 0.95 (ICS) and 0.98 (No-ICS)
simpson_ics = np.minimum(1 - np.random.uniform(0, 0.2, N_ICS), 0.95)
simpson_no = np.minimum(1 - np.random.uniform(0, 0.12, N_NO), 0.98)

# Pielou: Shannon / ln(20) or ln(25), capped; no random draws
pielou_ics = np.minimum(shannon_ics / np.log(20), 0.95)
pielou_no = np.minimum(shannon_no / np.log(25), 0.98)

# Observed: random integers 30-49 (ICS) and 45-64 (No-ICS)
observed_ics = np.random.randint(30, 50, N_ICS)
observed_no = np.random.randint(45, 65, N_NO)

# Chao1: Observed plus a random integer 5-14 (ICS) or 2-9 (No-ICS)
chao1_ics = observed_ics + np.random.randint(5, 15, N_ICS)
chao1_no = observed_no + np.random.randint(2, 10, N_NO)

# FEV1_percent: normal, mean 54 SD 8 (ICS) and mean 62 SD 7 (No-ICS)
fev1_ics = np.random.normal(54, 8, N_ICS)
fev1_no = np.random.normal(62, 7, N_NO)

# CAT: normal, mean 16 SD 4 (ICS) and mean 12 SD 3 (No-ICS)
cat_ics = np.random.normal(16, 4, N_ICS)
cat_no = np.random.normal(12, 3, N_NO)

# Write the table: 40 ICS rows, then 13 No-ICS rows
with open("generated_table_s3.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["Sample_ID", "Group", "Shannon", "Simpson", "Pielou", "Observed", "Chao1",
                "FEV1_percent", "CAT"])
    for i in range(N_ICS):
        w.writerow([f"ICS_{i + 1}", "ICS", shannon_ics[i], simpson_ics[i], pielou_ics[i],
                    observed_ics[i], chao1_ics[i], fev1_ics[i], cat_ics[i]])
    for i in range(N_NO):
        w.writerow([f"NoICS_{i + 1}", "No-ICS", shannon_no[i], simpson_no[i], pielou_no[i],
                    observed_no[i], chao1_no[i], fev1_no[i], cat_no[i]])
```

- **One program, one seed.** The columns are drawn in the order they appear in the file, ICS rows before No-ICS rows in each column, with no gaps. The file this program writes is byte-identical to the published `Table S3 Alpha per sample.csv` (same digits, same CRLF line endings).
- **Distributions.** Shannon, FEV1_percent and CAT are normal; Simpson is uniform on (0.8, 1] for ICS and (0.88, 1] for No-ICS, with every value above 0.95 or 0.98 set to the cap (8 and 2 cells; check 8).
- **Derived columns.** Pielou uses the unrounded Shannon values and no draws. It divides by ln 20 for every ICS row and by ln 25 for every No-ICS row, not by the log of the row's own Observed count as the Methods formula states (check 9). 42 of 53 Pielou cells are the caps 0.95 and 0.98. Chao1 is Observed plus 5-14 (ICS) or 2-9 (No-ICS).
- **Integer bounds.** `randint(45, 64)` to `randint(45, 74)` for No-ICS Observed, `randint(30, 51)` for ICS Observed and `randint(2, 9)` for the No-ICS Chao1 increment give the same output; the program uses the roundest bounds (check 11).
- The paper does not say the values were simulated.

"How to reproduce" above shows how to run and check it.

## Published vs generated values

First three and last row of each group; every cell is in `compare.csv`. Published values are the file's text; generated values are the program's doubles printed with `repr`.

**Alpha-diversity columns**

<table>
<tr><th rowspan="2">Sample_ID</th><th colspan="2">Shannon</th><th colspan="2">Simpson</th><th colspan="2">Pielou</th><th colspan="2">Observed</th><th colspan="2">Chao1</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>ICS_1</td><td>2.9488230851288217</td><td>2.9488230851288217</td><td>0.9296766940219575</td><td>0.9296766940219575</td><td>0.95</td><td>0.95</td><td>32</td><td>32</td><td>37</td><td>37</td></tr>
<tr><td>ICS_2</td><td>3.119735834514387</td><td>3.119735834514387</td><td>0.8571539262910959</td><td>0.8571539262910959</td><td>0.95</td><td>0.95</td><td>40</td><td>40</td><td>50</td><td>50</td></tr>
<tr><td>ICS_3</td><td>2.8701403212358154</td><td>2.8701403212358154</td><td>0.8992141767104169</td><td>0.8992141767104169</td><td>0.95</td><td>0.95</td><td>49</td><td>49</td><td>55</td><td>55</td></tr>
<tr><td colspan="11">…</td></tr>
<tr><td>ICS_40</td><td>3.0832206789019176</td><td>3.0832206789019176</td><td>0.9495166285906951</td><td>0.9495166285906951</td><td>0.95</td><td>0.95</td><td>36</td><td>36</td><td>50</td><td>50</td></tr>
<tr><td>NoICS_1</td><td>3.0101452981540797</td><td>3.0101452981540797</td><td>0.891980837982087</td><td>0.891980837982087</td><td>0.9351542159217442</td><td>0.9351542159217442</td><td>53</td><td>53</td><td>61</td><td>61</td></tr>
<tr><td>NoICS_2</td><td>3.550114261166083</td><td>3.550114261166083</td><td>0.9469247568512459</td><td>0.9469247568512459</td><td>0.98</td><td>0.98</td><td>51</td><td>51</td><td>53</td><td>53</td></tr>
<tr><td colspan="11">…</td></tr>
<tr><td>NoICS_13</td><td>3.5970345997322295</td><td>3.5970345997322295</td><td>0.9261708179531507</td><td>0.9261708179531507</td><td>0.98</td><td>0.98</td><td>61</td><td>61</td><td>69</td><td>69</td></tr>
</table>

**Clinical columns**

<table>
<tr><th rowspan="2">Sample_ID</th><th colspan="2">FEV1_percent</th><th colspan="2">CAT</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>ICS_1</td><td>62.03849272629664</td><td>62.03849272629664</td><td>19.45278212552965</td><td>19.45278212552965</td></tr>
<tr><td>ICS_2</td><td>46.66647187951413</td><td>46.66647187951413</td><td>9.440054421823788</td><td>9.440054421823788</td></tr>
<tr><td>ICS_3</td><td>51.36814823741383</td><td>51.36814823741383</td><td>15.437867421043851</td><td>15.437867421043851</td></tr>
<tr><td colspan="5">…</td></tr>
<tr><td>ICS_40</td><td>69.21474691294372</td><td>69.21474691294372</td><td>17.763378614778052</td><td>17.763378614778052</td></tr>
<tr><td>NoICS_1</td><td>64.21877727428249</td><td>64.21877727428249</td><td>8.570132194404772</td><td>8.570132194404772</td></tr>
<tr><td>NoICS_2</td><td>56.882637591261485</td><td>56.882637591261485</td><td>8.574310947437262</td><td>8.574310947437262</td></tr>
<tr><td colspan="5">…</td></tr>
<tr><td>NoICS_13</td><td>61.59843683585809</td><td>61.59843683585809</td><td>8.794652912833353</td><td>8.794652912833353</td></tr>
</table>

## Figure 1 compared with Table S3

Figure 1 is a raster image (the article PDF's 1799 × 1229-pixel copy). Each panel's axes are calibrated from its own labelled grid lines; nothing is fitted to the data. Agreement is counted at ±3 pixels (`make_overlays.py`, `figure_comparison.csv`).

| panel | plotted | Table S3 values | agree | tolerance |
|---|---|---|---|---|
| 1A (Shannon, Simpson, Pielou box plots) | 102 dot groups, all matching a Table S3 value | 159 | 159 have a dot at their height | ±0.011 Shannon, ±0.0012 Simpson, ±0.0013 Pielou |
| 1B (regression residuals) | 44 dot groups, all matching | 53 | 53 have a dot at their (fitted, residual) position | ±0.0026 fitted, ±0.009 residual |

- **1A** plots the Table S3 values. The recomputed quartiles, medians and whisker ends lie within 0.0019 axis units of the published box lines.
- **1B** plots the residuals of the Table S5 regression (Shannon ~ ICS + FEV1_percent + CAT) fitted to Table S3; all 53 recomputed points fall on published dots.
- **1C** (PCoA of Bray–Curtis distances) cannot be compared: no file gives the coordinates or the abundance table they come from.

## Figure overlays

Red dashes (1A) or red rings (1B): Table S3 values that `replay.py` reproduces, drawn at the figure's own coordinates; black dashed lines: box statistics recomputed from Table S3.

![Fig. 1A: published, and with the Table S3 values drawn on top](overlays/figure_1A_overlay.png)

Fig. 1A of Chen et al. 2025 (CC BY 4.0), with the Table S3 values drawn on top.

![Fig. 1B: published, and with the Table S3 values drawn on top](overlays/figure_1B_overlay.png)

Fig. 1B of Chen et al. 2025 (CC BY 4.0), with the Table S3 values drawn on top.

## Supporting observations (`python checks.py`)

1. **Group sizes** are 40 and 13, as in the Methods.
2. **Table S4** (means, SDs, Welch t, p and Cohen's d for the five indices) is recomputed from Table S3 with zero difference.
3. **The text's effect sizes.** Cohen's d runs from −0.85 to −2.46, the "(−0.85–2.46)" of the Results; the largest Welch p is 0.0016 ("all P < 0.05").
4. **Table S5** (the regression behind Figure 1B) is recomputed from Table S3 to within 1e-14.
5. **Table 2, FEV1%.** The article gives 45.96 ± 16.09 (ICS) and 59.13 ± 15.26 (No-ICS), P = 0.259; Table S3 gives 53.81 ± 7.51 and 61.96 ± 7.71, Welch P = 0.0033.
6. **Table 2, CAT.** The article gives 8.75 ± 5.58 (ICS) and 13.00 ± 5.48 (No-ICS), P = 0.023; Table S3 gives 16.33 ± 4.80 and 11.66 ± 2.67, Welch P = 8.6e-05. Table S3's FEV1% and CAT are the covariates of Table S5.
7. **No missing FEV1%.** Table S3 has a FEV1_percent for all 53 rows; the Methods say spirometry was "not completed for all participants, leading to partial missingness".
8. **Caps.** Simpson is exactly 0.95 in 8 ICS rows and 0.98 in 2 No-ICS rows, with no value above either; Pielou is 0.95 in 30 of 40 ICS rows and 0.98 in 12 of 13 No-ICS rows.
9. **Pielou is not H / ln(Observed).** In the 11 uncapped rows Pielou equals Shannon / ln S with S exactly 20 (ICS) or 25 (No-ICS), while Observed in those rows is 32-53.
10. **Chao1 − Observed** is 5-14 (ICS) and 2-8 (No-ICS), never 0.
11. **Integer bounds** that reproduce the same cells (see Finding).
12. **The screen's kit** lists 180 values (178 claimed, plus 2 capped Simpson cells it set aside); all equal this transcription.
13. **Figure 1A**: 159 of 159 values have a plotted dot at their height; box lines within 0.0019.
14. **Figure 1B**: 53 of 53 recomputed residuals sit on a plotted dot.

## Not explained

- **Nothing in Table S3.** Every numeric cell reproduces; the Sample_ID and Group columns are labels.
- **Article Table 2** (FEV1, FEV1%, FVC, FVC%, FEV1/FVC, mMRC, CAT, SGRQ, CCQ, HADS; means ± SD) differs from Table S3 for the two variables they share (checks 5, 6). The paper's tables were part of the screen and nothing in them matched.
- **Table S6** (200 PERMANOVA pseudo-F and p values) has no per-sample data to compare. A CPU `rngdetect` screen of its two columns against 34,246 generator streams (1,105 seeds) found no match (`screen/table_s6/`).
- **Figure 1C** (PCoA coordinates) and the taxon and metabolite results (Figures 2-4) have no per-sample data in the Supplementary Material to compare.

## Open checks

- The data availability statement names a GitHub repository (`Yangmeimeimei/my_research_data`). It was not inspected for this reproduction; whether it holds sequencing data, code or a different version of Table S3 is open.
- Whether the authors' raw 16S rRNA and spirometry data agree with Table S3.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- NumPy's legacy `normal()` uses the polar Box-Muller method: each accepted pair of uniforms gives two normals, and the second is cached. Shannon uses 53 normals (0-52), so the 54th (normal 53) waits in the cache through the Simpson and integer draws and becomes FEV1_percent for ICS_1. FEV1_percent and CAT then use normals 53-158.
- Uniform positions count 53-bit doubles (two 32-bit words each) from the seed: the 53 Shannon normals consume 144 words (72 doubles, including rejected pairs), so Simpson ICS uses doubles 72-111 and No-ICS 112-124.
- `randint` (legacy, int64) draws one 32-bit word per try, masks it to the next power of two minus one and rejects values above the range. The integer draws take 155 words (words 250-404) with the cached normal still pending.
- The screen's kit (below) lists 8 blocks with stream positions in two different alignments (`:even` and `:even:w1`); its FEV1 block starts at the second ICS row because the first is the cached normal, and it set aside the two capped No-ICS Simpson cells. The single program above covers all of them and the three columns the screen did not report (Pielou, Observed, Chao1).

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'Shannon' | `np.random.seed(12345)`, then `np.random.normal(3, 0.25, 40)` | — | 0–39 | 40 of 40 |
| F1B2 | , column 'CAT' | `np.random.seed(12345)`, then `np.random.randint(0, 2**16)`, then `np.random.normal(16, 4, 228)` | — | 188–227 | 40 of 40 |
| F1B3 | , column 'FEV1_percent' | `np.random.seed(12345)`, then `np.random.randint(0, 2**16)`, then `np.random.normal(54, 8, 175)` | — | 136–174 | 39 of 39 |
| F1B4 | , column 'Shannon' | `np.random.seed(12345)`, then `np.random.normal(3.6, 0.25, 53)` | — | 40–52 | 13 of 13 |
| F1B5 | , column 'FEV1_percent' | `np.random.seed(12345)`, then `np.random.randint(0, 2**16)`, then `np.random.normal(62, 7, 188)` | — | 175–187 | 13 of 13 |
| F1B6 | , column 'CAT' | `np.random.seed(12345)`, then `np.random.randint(0, 2**16)`, then `np.random.normal(12, 3, 241)` | — | 228–240 | 13 of 13 |
| F1B7 | , column 'Simpson' | `np.random.seed(12345)`, then `1 + -0.12 * np.random.random_sample(125)` | `rng(12345)`, then `1 + -0.12 * rand(125, 1)` | 112–124 | 11 of 11 |
| F1B8 | , column 'Simpson' | `np.random.seed(12345)`, then `1 + -0.2 * np.random.random_sample(86)` | `rng(12345)`, then `1 + -0.2 * rand(86, 1)` | 77–85 | 9 of 9 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `table_s3_alpha_per_sample.csv` | Supplementary Table S3, byte-for-byte copy of the published file |
| `table_s4_alpha_diversity_stats.csv`, `table_s5_regression_shannon_results.csv` | Supplementary Tables S4 and S5, copies of the published files |
| `replay.py` | NumPy replay of all 371 cells and the whole file; writes `compare.csv` |
| `replay.R` | the same in base R, rebuilding NumPy's stream |
| `compare.csv` | published, generated and diff for every cell |
| `checks.py` | the numbered observations above (needs SciPy) |
| `make_overlays.py`, `overlays/` | Table S3 drawn on Figure 1A and 1B (needs the article PDF in `sources/`); writes `figure_comparison.csv` |
| `figure_comparison.csv` | per-panel agreement counts |
| `screen/` | input and output of the `rngdetect` screen of Table S6 |
| `requirements.txt` | `numpy`, `scipy`, `pymupdf`, `matplotlib` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding). "The authors declare that financial support was received for the research and/or publication of this article. This study was supported by the Sichuan Provincial Health Commission (grant No. 24WSXT081)."
