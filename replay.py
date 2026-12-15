"""Regenerate Supplementary Table S3 ("Alpha per sample") of Chen et al. 2025 with NumPy and
compare every numeric cell with the published file.

One program, seeded once with np.random.seed(12345), draws the seven numeric columns in the
order they appear in the file, ICS rows (40) before No-ICS rows (13) in each column. Pielou is
computed from Shannon and uses no draws. The comparison is exact: a cell counts as reproduced
only if the published number, read as a double, equals the generated double bit for bit.

Writes compare.csv (Sample_ID, Group, then published / generated / diff for each column) and
exits non-zero if any cell differs.
"""

import csv
import io
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PUBLISHED = HERE / "table_s3_alpha_per_sample.csv"
COLUMNS = ["Shannon", "Simpson", "Pielou", "Observed", "Chao1", "FEV1_percent", "CAT"]
N_ICS, N_NO = 40, 13

# --- the generating program ---------------------------------------------------------------
rs = np.random.RandomState(12345)          # identical to np.random.seed(12345)

shannon_ics = rs.normal(3.0, 0.25, N_ICS)                        # stream normals 0-39
shannon_no = rs.normal(3.6, 0.25, N_NO)                          # stream normals 40-52
simpson_ics = np.minimum(1 - rs.uniform(0, 0.2, N_ICS), 0.95)    # uniforms 72-111
simpson_no = np.minimum(1 - rs.uniform(0, 0.12, N_NO), 0.98)     # uniforms 112-124
pielou_ics = np.minimum(shannon_ics / np.log(20), 0.95)          # no draws
pielou_no = np.minimum(shannon_no / np.log(25), 0.98)            # no draws
observed_ics = rs.randint(30, 50, N_ICS)
observed_no = rs.randint(45, 65, N_NO)
chao1_ics = observed_ics + rs.randint(5, 15, N_ICS)
chao1_no = observed_no + rs.randint(2, 10, N_NO)
fev1_ics = rs.normal(54, 8, N_ICS)        # the first value is the normal cached since Shannon
fev1_no = rs.normal(62, 7, N_NO)
cat_ics = rs.normal(16, 4, N_ICS)
cat_no = rs.normal(12, 3, N_NO)

GEN = {
    "Shannon": np.r_[shannon_ics, shannon_no],
    "Simpson": np.r_[simpson_ics, simpson_no],
    "Pielou": np.r_[pielou_ics, pielou_no],
    "Observed": np.r_[observed_ics, observed_no],
    "Chao1": np.r_[chao1_ics, chao1_no],
    "FEV1_percent": np.r_[fev1_ics, fev1_no],
    "CAT": np.r_[cat_ics, cat_no],
}
IDS = [f"ICS_{i}" for i in range(1, N_ICS + 1)] + [f"NoICS_{i}" for i in range(1, N_NO + 1)]
GROUPS = ["ICS"] * N_ICS + ["No-ICS"] * N_NO

# --- compare with the published file -------------------------------------------------------
rows = list(csv.DictReader(open(PUBLISHED, encoding="utf-8")))
assert [r["Sample_ID"] for r in rows] == IDS and [r["Group"] for r in rows] == GROUPS

out, ok, total = [], {c: 0 for c in COLUMNS}, 0
for i, r in enumerate(rows):
    rec = {"Sample_ID": r["Sample_ID"], "Group": r["Group"]}
    for c in COLUMNS:
        pub = float(r[c])
        gen = GEN[c][i]
        gen = int(gen) if c in ("Observed", "Chao1") else float(gen)
        d = pub - gen
        rec[f"{c}_published"] = r[c]
        rec[f"{c}_generated"] = repr(gen)
        rec[f"{c}_diff"] = "0" if d == 0 else f"{d:.2e}"
        ok[c] += d == 0
    total += 1
    out.append(rec)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

for c in COLUMNS:
    print(f"{c:13s} {ok[c]:2d} of {total} cells reproduced exactly")

# the whole file: Python's csv writer (default CRLF line ends) on the generated columns
buf = io.StringIO()
w = csv.writer(buf)
w.writerow(["Sample_ID", "Group"] + COLUMNS)
for i in range(total):
    w.writerow([IDS[i], GROUPS[i]] + [GEN[c][i] for c in COLUMNS])
same_bytes = buf.getvalue().encode("utf-8") == PUBLISHED.read_bytes()
print(f"\nWhole file written with csv.writer is byte-identical to the published Table S3: {same_bytes}")

n_ok, n = sum(ok.values()), total * len(COLUMNS)
print(f"\n{n_ok} of {n} numeric cells of Table S3 reproduced exactly "
      f"(NumPy RandomState(12345), one program, 7 columns x {total} rows).")
sys.exit(0 if n_ok == n else 1)
