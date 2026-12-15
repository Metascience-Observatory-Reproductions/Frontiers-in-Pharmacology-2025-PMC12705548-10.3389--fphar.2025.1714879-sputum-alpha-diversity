"""Consistency checks on Supplementary Table S3 that need no random-number generator.

Each numbered observation is cited in README.md. Reads the transcribed Tables S3, S4 and S5,
figure_comparison.csv (written by make_overlays.py) and, if present, the screen's replay kit.
"""

import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "table_s3_alpha_per_sample.csv", encoding="utf-8")))
s4 = list(csv.DictReader(open(HERE / "table_s4_alpha_diversity_stats.csv", encoding="utf-8")))
s5 = list(csv.DictReader(open(HERE / "table_s5_regression_shannon_results.csv", encoding="utf-8")))
col = lambda c: np.array([float(r[c]) for r in rows])
ics = np.array([r["Group"] == "ICS" for r in rows])
no = ~ics
n = 0


def obs(text):
    global n
    n += 1
    print(f"{n}. {text}")


# 1. group sizes
obs(f"Group sizes: {ics.sum()} ICS and {no.sum()} No-ICS rows (Methods: \"53 stable COPD patients "
    f"(40 ICS users and 13 non-users)\").")

# 2. Table S4 recomputed from Table S3
worst = {"mean/sd": 0.0, "t": 0.0, "p (relative)": 0.0, "Cohen's d": 0.0}
for r in s4:
    a, b = col(r["Metric"])[ics], col(r["Metric"])[no]
    t, p = stats.ttest_ind(a, b, equal_var=False)
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    d = (a.mean() - b.mean()) / sp
    for k, v in [("mean/sd", abs(a.mean() - float(r["mean_ICS"]))), ("mean/sd", abs(a.std(ddof=1) - float(r["sd_ICS"]))),
                 ("mean/sd", abs(b.mean() - float(r["mean_NoICS"]))), ("mean/sd", abs(b.std(ddof=1) - float(r["sd_NoICS"]))),
                 ("t", abs(t - float(r["t"]))), ("p (relative)", abs(p / float(r["p"]) - 1)), ("Cohen's d", abs(d - float(r["Cohen_d"])))]:
        worst[k] = max(worst[k], v)
obs("Table S4 (alpha_diversity_stats) is recomputed from Table S3 for all 5 indices: Welch's t-test "
    "and Cohen's d with the pooled SD. Largest differences: "
    + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()) + ".")

ds = [float(r["Cohen_d"]) for r in s4]
ps = [float(r["p"]) for r in s4]
obs(f"Cohen's d in Table S4 runs from {max(ds):.2f} to {min(ds):.2f} (Results: \"moderate-to-large range "
    f"(−0.85–2.46)\"); the largest Welch p is {max(ps):.4f} (Results: \"all P < 0.05\").")

# 3. Table S5 recomputed
y = col("Shannon")
X = np.c_[np.ones(len(y)), ics.astype(float), col("FEV1_percent"), col("CAT")]
beta, *_ = np.linalg.lstsq(X, y, rcond=None)
res = y - X @ beta
dof = len(y) - X.shape[1]
se = np.sqrt(np.diag(res @ res / dof * np.linalg.inv(X.T @ X)))
pv = 2 * stats.t.sf(np.abs(beta / se), dof)
dev = max(max(abs(beta[i] - float(r["coef"])), abs(se[i] - float(r["stderr"]))) for i, r in enumerate(s5))
dp = max(abs(pv[i] / float(r["pval"]) - 1) for i, r in enumerate(s5))
obs(f"Table S5 (Shannon ~ ICS + FEV1_percent + CAT, ordinary least squares) is recomputed from Table S3: "
    f"coefficients and standard errors within {dev:.1e}, p-values within a relative {dp:.1e}. "
    f"ICS coefficient {beta[1]:.4f} (p = {pv[1]:.2e}).")

# 4. Table 2 of the article against Table S3
t2 = {"FEV1_percent": ((45.96, 16.09), (59.13, 15.26), 0.259), "CAT": ((8.75, 5.58), (13.00, 5.48), 0.023)}
for c, ((m1, s1), (m2, s2), p_pub) in t2.items():
    a, b = col(c)[ics], col(c)[no]
    pw = stats.ttest_ind(a, b, equal_var=False).pvalue
    obs(f"Table 2 {c.replace('_percent', '%')}: article ICS {m1:.2f} ± {s1:.2f}, No-ICS {m2:.2f} ± {s2:.2f}, "
        f"P = {p_pub}; Table S3 gives ICS {a.mean():.2f} ± {a.std(ddof=1):.2f}, No-ICS {b.mean():.2f} ± "
        f"{b.std(ddof=1):.2f}, Welch P = {pw:.1e}.")
obs(f"Table S3 has a FEV1_percent value for all {len(rows)} rows; the Methods say \"spirometric assessments "
    "were not completed for all participants, leading to partial missingness in pulmonary function data\".")

# 5. capped values
sim, pie = col("Simpson"), col("Pielou")
obs(f"Capped cells: Simpson equals 0.95 in {(sim[ics] == 0.95).sum()} ICS rows (no ICS value above 0.95) and 0.98 in "
    f"{(sim[no] == 0.98).sum()} No-ICS rows (none above 0.98); Pielou equals 0.95 in {(pie[ics] == 0.95).sum()} of 40 "
    f"ICS rows and 0.98 in {(pie[no] == 0.98).sum()} of 13 No-ICS rows.")

# 6. Pielou against the Methods formula J = H / ln S
sh, ob = col("Shannon"), col("Observed")
unc = pie < np.where(ics, 0.95, 0.98)
S_implied = np.exp(sh[unc] / pie[unc])
j_methods = sh / np.log(ob)
obs(f"Pielou below the cap ({unc.sum()} rows) equals Shannon / ln S with S = "
    f"{', '.join(f'{v:.6f}' for v in sorted(set(np.round(S_implied, 6))))} "
    f"(20 for all ICS rows, 25 for the No-ICS row), whereas Observed in the same rows is "
    f"{int(ob[unc].min())}-{int(ob[unc].max())}. Shannon / ln(Observed), the Methods formula, would give "
    f"{j_methods.min():.3f}-{j_methods.max():.3f} across all rows.")

# 7. Chao1 vs Observed
dif = col("Chao1") - ob
obs(f"Chao1 - Observed is {int(dif[ics].min())}-{int(dif[ics].max())} in ICS rows and "
    f"{int(dif[no].min())}-{int(dif[no].max())} in No-ICS rows; never 0 or negative.")


# 8. which randint upper bounds give the same output
def rerun(o_ics_hi, o_no_hi, c_ics_hi, c_no_hi):
    rs = np.random.RandomState(12345)
    rs.normal(3.0, 0.25, 40); rs.normal(3.6, 0.25, 13); rs.uniform(0, 0.2, 40); rs.uniform(0, 0.12, 13)
    o1 = rs.randint(30, o_ics_hi, 40); o2 = rs.randint(45, o_no_hi, 13)
    c1 = o1 + rs.randint(5, c_ics_hi, 40); c2 = o2 + rs.randint(2, c_no_hi, 13)
    rest = np.r_[rs.normal(54, 8, 40), rs.normal(62, 7, 13), rs.normal(16, 4, 40), rs.normal(12, 3, 13)]
    return (np.array_equal(np.r_[o1, o2], ob) and np.array_equal(np.r_[c1, c2], col("Chao1"))
            and np.array_equal(rest, np.r_[col("FEV1_percent"), col("CAT")]))


base = [50, 65, 15, 10]
lo = [30, 45, 5, 2]
names = ["Observed ICS randint(30, hi)", "Observed No-ICS randint(45, hi)", "Chao1 ICS extra randint(5, hi)",
         "Chao1 No-ICS extra randint(2, hi)"]
alts = []
for k in range(4):
    good = []
    for hi in range(lo[k] + 2, lo[k] + 70):
        b = list(base)
        b[k] = hi
        if rerun(*b):
            good.append(hi)
    alts.append(f"{names[k]}: hi = {good[0]}-{good[-1]}" if good == list(range(good[0], good[-1] + 1)) else f"{names[k]}: hi in {good}")
obs("Integer columns: these upper bounds reproduce Observed, Chao1 and every later draw (one bound varied at a "
    "time): " + "; ".join(alts) + ".")

# 9. the screen's replay kit
kit = HERE / "rngdetect_replay_kit" / "published_values.csv"
if kit.exists():
    k = list(csv.DictReader(open(kit, encoding="utf-8")))
    cells = {}
    for r in rows:
        cells[r["Sample_ID"]] = r
    letters = {"C": "Shannon", "D": "Simpson", "E": "Pielou", "F": "Observed", "G": "Chao1", "H": "FEV1_percent", "I": "CAT"}
    bad = 0
    for r in k:
        cell = r["location"].split()[-1]
        c, row = letters[cell[0]], int(cell[1:]) - 2
        bad += float(rows[row][c]) != float(r["published"])
    obs(f"The screen's replay kit lists {len(k)} values; {len(k) - bad} equal this transcription, {bad} differ.")

# 10. figure comparison
fc = HERE / "figure_comparison.csv"
if fc.exists():
    for r in csv.DictReader(open(fc, encoding="utf-8")):
        obs(f"Figure {r['panel']}: {r['result']}")
