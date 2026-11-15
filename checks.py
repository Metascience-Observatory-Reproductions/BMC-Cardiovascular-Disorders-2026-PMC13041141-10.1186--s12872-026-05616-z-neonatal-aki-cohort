"""Consistency checks that need no generator (except 1 and 5, which reuse replay.py's stream).

Compares the supplementary dataset with what the paper prints in Tables 1 and 2 and its Results text.
Run:  python checks.py
"""
import math
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

import replay

HERE = Path(__file__).resolve().parent
rows = replay.load()
col = lambda name, grp: np.array([float(r[name]) for r in rows if r["Group"] == grp])
allcol = lambda name: np.array([float(r[name]) for r in rows])
q = lambda x: np.percentile(x, [50, 25, 75])


def fmt(x, nd):
    return f"{x[0]:.{nd}f} [{x[1]:.{nd}f}-{x[2]:.{nd}f}]"


print("1. Stream layout: the blocks follow each other with no gap (positions in 32-bit uniforms, 0-based)")
pos = 0
for name, n in [("Age_days AKI", 74), ("Age_days Control", 50), ("Gestational_age_weeks AKI", 74),
                ("Gestational_age_weeks Control", 50), ("Birth_weight_g AKI", 74), ("Birth_weight_g Control", 50)]:
    print(f"   {name:32s} rnorm  uniforms {pos:4d}-{pos + 2 * n - 1:4d}  (normal draws {pos // 2}-{pos // 2 + n - 1})")
    pos += 2 * n
for name, n in [("Sex AKI", 74), ("Sex Control", 50)]:
    print(f"   {name:32s} binary  uniforms {pos:4d}-{pos + n - 1:4d}")
    pos += n
for name, n in [("ICU_days AKI", 74), ("ICU_days Control", 50), ("Hospital_days AKI", 74), ("Hospital_days Control", 50)]:
    print(f"   {name:32s} rnorm  uniforms {pos:4d}-{pos + 2 * n - 1:4d}  (normal draws {pos // 2}-{pos // 2 + n - 1})")
    pos += 2 * n
for name, n in [("Mortality_ICU AKI", 74), ("Sepsis AKI", 74), ("Sepsis Control", 50)]:
    print(f"   {name:32s} binary  uniforms {pos:4d}-{pos + n - 1:4d}")
    pos += n
print(f"   total {pos} uniforms; Mortality_ICU of the controls (all 0) takes no draws")

print("\n2. Table 1 (median [IQR]) against the supplementary file; paper value | file value, AKI and control")
t1 = {"Gestational_age_weeks": ("38.0 [36.0-39.0]", "39.0 [37.0-40.0]", 0.019, 1),
      "Birth_weight_g": ("3000 [2900-3500]", "3445 [2900-3843.5]", 0.047, 0),
      "ICU_days": ("29.5 [14.0-46.0]", "2.0 [1.0-5.0]", None, 1),
      "Hospital_days": ("34.0 [18.8-56.3]", "23.5 [11.3-35.5]", 0.004, 1)}
for name, (pa, pc, p, nd) in t1.items():
    a, c = col(name, "AKI"), col(name, "Control")
    pv = mannwhitneyu(a, c).pvalue
    print(f"   {name:22s} AKI {pa:18s} | {fmt(q(a), nd):22s} control {pc:18s} | {fmt(q(c), nd):22s}"
          f" p printed {p if p else '<0.001'} | file {pv:.2g} (Mann-Whitney)")

print("\n3. Age at surgery: paper says 'median age at surgery was 10 (6-15) days' and a range of 2-27 days")
a = allcol("Age_days")
print(f"   file: median {np.median(a):.0f}, IQR {np.percentile(a, 25):.0f}-{np.percentile(a, 75):.0f}, "
      f"range {a.min():.0f}-{a.max():.0f}, n={len(a)}")

print("\n4. Table 2 counts against the file (AKI n=74 in the file; the table's percentages use 72)")
male_a = sum(r["Sex"] == "Male" for r in rows if r["Group"] == "AKI")
male_c = sum(r["Sex"] == "Male" for r in rows if r["Group"] == "Control")
print(f"   Male sex      table 49 (68.1% = 49/72), 21 (42.0% = 21/50) | file {male_a}/74, {male_c}/50")
sep_a = col("Sepsis", "AKI").sum(); sep_c = col("Sepsis", "Control").sum()
print(f"   Sepsis        table 17 (23.6% = 17/72), 5 (10.0%)          | file {sep_a:.0f}/74, {sep_c:.0f}/50")
mort_a = col("Mortality_ICU", "AKI").sum(); mort_c = col("Mortality_ICU", "Control").sum()
print(f"   ICU mortality table 24 (33.3% = 24/72), 0 (0.0%)           | file {mort_a:.0f}/74, {mort_c:.0f}/50")

print("\n5. Binary columns: each cut-point is only known to lie in an interval (u < t is Male / Female; u >= t is 1)")
gen, sex, mort, sepsis = replay.generate()
def interval(draws, labels, lt_label):
    lo = max(d for d, l in zip(draws, labels) if l == lt_label)
    hi = min(d for d, l in zip(draws, labels) if l != lt_label)
    return lo, hi
ia = [i for i, r in enumerate(rows) if r["Group"] == "AKI"]
ic = [i for i, r in enumerate(rows) if r["Group"] == "Control"]
for name, draws, labels, lt in [
        ("Sex AKI: Male iff u < t", sex[0], [rows[i]["Sex"] for i in ia], "Male"),
        ("Sex Control: Female iff u < t", sex[1], [rows[i]["Sex"] for i in ic], "Female"),
        ("Mortality_ICU AKI: 1 iff u >= t", mort, [rows[i]["Mortality_ICU"] for i in ia], "0"),
        ("Sepsis AKI: 1 iff u >= t", sepsis[0], [rows[i]["Sepsis"] for i in ia], "0"),
        ("Sepsis Control: 1 iff u >= t", sepsis[1], [rows[i]["Sepsis"] for i in ic], "0")]:
    lo, hi = interval(draws, labels, lt)
    k = sum(1 for l in labels if l == lt)
    # chance that independent random labels with this split are perfectly separated by one cut-point on the draws,
    # in either direction: 2 / C(n, k)
    p_sep = 2 / math.comb(len(draws), k)
    print(f"   {name:34s} t in ({lo:.4f}, {hi:.4f}]  ({len(draws)} cells, {k} of them '{lt}'; "
          f"chance of a perfect separation by luck {p_sep:.1e})")

print("\n6. Cells held at a bound (published value equals the bound, the generated value lies beyond it)")
import csv
with open(HERE / "compare.csv", newline="", encoding="utf-8") as f:
    cmp_ = list(csv.DictReader(f))
for r in cmp_:
    if r["held_at_bound"]:
        c = r["held_at_bound"]
        print(f"   {r['Patient_ID']} {r['Group']:8s} {c:14s} published {r[c + '_published']:>5s}  generated {float(r[c + '_generated']):.3f}")
print(f"   {sum(1 for r in cmp_ if r['held_at_bound'])} rows")

print("\n7. Pairwise rank correlations (Spearman rho within the AKI group)")
A = {n: col(n, "AKI") for n in ("Age_days", "Gestational_age_weeks", "Birth_weight_g", "ICU_days", "Hospital_days", "Mortality_ICU")}
for x, y in [("Gestational_age_weeks", "Birth_weight_g"), ("ICU_days", "Hospital_days"), ("Mortality_ICU", "ICU_days"),
             ("Age_days", "Birth_weight_g")]:
    r, p = spearmanr(A[x], A[y])
    print(f"   {x:22s} vs {y:22s} rho {r:+.2f} (p {p:.2f})")
n_bad = sum(float(r["ICU_days"]) > float(r["Hospital_days"]) for r in rows)
n_bad_a = sum(float(r["ICU_days"]) > float(r["Hospital_days"]) for r in rows if r["Group"] == "AKI")
print(f"   rows with ICU_days > Hospital_days: {n_bad} of {len(rows)} ({n_bad_a} AKI, {n_bad - n_bad_a} control)")
print(f"   rows with Mortality_ICU = 1 and a printed Hospital_days: {int(col('Mortality_ICU', 'AKI').sum())}"
      " (no discharge column in the file)")
