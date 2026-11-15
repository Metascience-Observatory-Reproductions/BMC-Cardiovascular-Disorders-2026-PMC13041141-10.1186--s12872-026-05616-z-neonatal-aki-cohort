"""Regenerate the supplementary dataset of PMC13041141 from R's set.seed(2025), rnorm() and runif()-based draws.

Paper: "Modifiable risk factors in type 1 cardiorenal syndrome in children with congenital heart disease: a
retrospective cohort study", Amanzholova, Morenko, Ashim, Nigmatullina, Baigalkanova, Jaulybayeva, Bekishev.
BMC Cardiovascular Disorders 26, 277 (2026). https://doi.org/10.1186/s12872-026-05616-z

The paper's Supplementary Material 2 (12872_2026_5616_MOESM2_ESM.csv, copied here under this repository's
name) lists 124 neonates, 74 in the AKI group (P001-P074) and 50 controls (P075-P124), with eight data
columns. One R program, seeded once, draws the columns in this order (stream positions in 32-bit uniforms):

    Age_days               AKI  floor(rnorm(74, 10, 3))     Control floor(rnorm(50, 12, 3))
    Gestational_age_weeks  AKI  round(rnorm(74, 38, 1.2), 1) Control round(rnorm(50, 39, 1), 1)
    Birth_weight_g         AKI  round(rnorm(74, 3000, 400))  Control round(rnorm(50, 3445, 450)), capped at 4500
    Sex                    AKI  Male if u < 0.68              Control Female if u < 0.58     (124 uniforms)
    ICU_days               AKI  max(1, floor(rnorm(74, 30, 12)))  Control max(1, floor(rnorm(50, 2.5, 1.5)))
    Hospital_days          AKI  round(rnorm(74, 34, 14))     Control max(5, floor(rnorm(50, 24, 10)))
    Mortality_ICU          AKI  1 if u >= 0.67 (rbinom(74, 1, 0.33)); Control all 0, no draws
    Sepsis                 AKI  1 if u >= 0.75; Control 1 if u >= 0.90

Each rnorm() takes two uniforms (R's inversion method), each binary draw one. The numeric (a, b) pairs are
the roundest that reproduce every cell; the binary thresholds are only known to lie inside the intervals
printed by checks.py. R's Mersenne Twister, its scrambling of the seed and its qnorm() are implemented here
with NumPy's raw 32-bit MT19937 words, so no R is needed. replay.R does the same in base R.

Run:  python replay.py     (needs only numpy; writes compare.csv; exits non-zero if any claimed cell differs)
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / (HERE.name + ".csv")
SEED = 2025
N_AKI, N_CON = 74, 50
def r_unif(seed, n):
    """R: set.seed(seed); runif(n)  (Mersenne Twister, R's default RNGkind)."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):                      # R's initial scrambling of the seed
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):                     # word 0 is R's position counter, words 1-624 the key
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    bg = np.random.MT19937()
    bg.state = {"bit_generator": "MT19937",
                "state": {"key": np.array(words[1:], dtype=np.uint32), "pos": 624}}
    u = bg.random_raw(n) * 2.3283064365386963e-10          # R: 32-bit word * 2^-32
    u = np.where(u <= 0.0, 0.5 * 2.328306437080797e-10, u)  # R's fixup() keeps u inside (0, 1)
    return np.where(1.0 - u <= 0.0, 1.0 - 0.5 * 2.328306437080797e-10, u)


def qnorm(p):
    """Wichura's AS241 (PPND16), the algorithm behind R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                        + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                     + 133.14166789178437745) * r + 3.387132872796366608) / \
            (((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
                 + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
              + 42.313330701600911252) * r + 1.0)
    r = math.sqrt(-math.log(min(p, 1.0 - p)))
    if r <= 5.0:
        r -= 1.6
        val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r
                   + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r
                + 4.6303378461565452959) * r + 1.42343711074968357734) / \
            (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r
                 + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r
              + 2.05319162663775882187) * r + 1.0)
    else:
        r -= 5.0
        val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r
                   + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r
                + 5.4637849111641143699) * r + 6.6579046435011037772) / \
            (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r
                 + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r
              + 0.59983220655588793769) * r + 1.0)
    return -val if q < 0 else val


def r_rnorm(seed, n):
    """R: set.seed(seed); rnorm(n)  (inversion: two uniforms per normal, BIG = 2^27)."""
    u = r_unif(seed, 2 * n)
    big = 134217728.0
    v = np.floor(big * u[0::2]) + u[1::2]
    return np.array([qnorm(x / big) for x in v])




class Stream:
    """Consume R's uniform stream in order: rnorm() takes two uniforms per value, a binary draw one."""

    def __init__(self, seed, n_uniforms):
        self.u = r_unif(seed, n_uniforms)
        self.pos = 0                                   # position in uniforms

    def normals(self, n):
        u = self.u[self.pos:self.pos + 2 * n]
        self.pos += 2 * n
        big = 134217728.0                              # R's BIG = 2^27
        v = np.floor(big * u[0::2]) + u[1::2]
        return np.array([qnorm(x / big) for x in v])

    def uniforms(self, n):
        u = self.u[self.pos:self.pos + n]
        self.pos += n
        return u


# column, rule, decimals, lower bound, upper bound, then (mean, sd) for AKI and for Control
NUMERIC = [
    ("Age_days",              "floor", 0, None, None, (10, 3),       (12, 3)),
    ("Gestational_age_weeks", "round", 1, None, None, (38, 1.2),     (39, 1)),
    ("Birth_weight_g",        "round", 0, None, 4500, (3000, 400),   (3445, 450)),
]
# After Birth_weight_g, Sex takes 124 uniforms; then ICU_days and Hospital_days (normal blocks again).
NUMERIC2 = [
    ("ICU_days",      "floor", 0, 1, None, (30, 12), (2.5, 1.5)),
    ("Hospital_days", ("round", "floor"), 0, 5, None, (34, 14), (24, 10)),
]
SEX_MALE_AKI, SEX_FEMALE_CON = 0.68, 0.58
MORT_AKI, SEPSIS_AKI, SEPSIS_CON = 0.67, 0.75, 0.90      # a draw u gives 1 when u >= threshold


def apply_rule(x, rule, dec, lo, hi):
    """The printed value for a generated value x, and whether a bound held it."""
    y = math.floor(x) if rule == "floor" else round(x, dec) if dec else float(round(x))
    held = False
    if lo is not None and y < lo:
        y, held = float(lo), True
    if hi is not None and y > hi:
        y, held = float(hi), True
    return (float(y) if dec else float(int(y))), held


def generate():
    """Return {column: (gen_aki, gen_con)} of unrounded generator output, plus the discrete draws."""
    st = Stream(SEED, 1562)
    gen = {}
    for col, rule, dec, lo, hi, a, c in NUMERIC:
        gen[col] = (a[0] + a[1] * st.normals(N_AKI), c[0] + c[1] * st.normals(N_CON))
    sex = (st.uniforms(N_AKI), st.uniforms(N_CON))                      # stream positions 744-867
    for col, rule, dec, lo, hi, a, c in NUMERIC2:
        gen[col] = (a[0] + a[1] * st.normals(N_AKI), c[0] + c[1] * st.normals(N_CON))
    assert st.pos == 1364
    mort = st.uniforms(N_AKI)
    sepsis = (st.uniforms(N_AKI), st.uniforms(N_CON))
    assert st.pos == 1562
    return gen, sex, mort, sepsis


def load():
    with open(DATA, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def diffstr(pub, gen):
    d = pub - gen
    return "0" if d == 0 else f"{d:.2e}"


def main():
    rows = load()
    gen, sex, mort, sepsis = generate()
    where = {"AKI": [i for i, r in enumerate(rows) if r["Group"] == "AKI"],
             "Control": [i for i, r in enumerate(rows) if r["Group"] == "Control"]}
    assert len(where["AKI"]) == N_AKI and len(where["Control"]) == N_CON
    out = [{"sheet_row": i + 2, "Patient_ID": r["Patient_ID"], "Group": r["Group"]} for i, r in enumerate(rows)]
    num_ok = num_n = held_n = 0
    cat_ok = cat_n = 0
    fails = []
    # --- numeric columns
    for col, rule, dec, lo, hi, a, c in NUMERIC + NUMERIC2:
        for gi, grp in enumerate(("AKI", "Control")):
            r_ = rule[gi] if isinstance(rule, tuple) else rule
            for k, i in enumerate(where[grp]):
                pub = float(rows[i][col])
                g = float(gen[col][gi][k])
                exp, held = apply_rule(g, r_, dec, lo, hi)
                ok = exp == pub
                num_n += 1
                num_ok += ok
                held_n += held
                if not ok:
                    fails.append((rows[i]["Patient_ID"], col, pub, g))
                out[i][col + "_published"] = rows[i][col]
                out[i][col + "_generated"] = repr(g)
                out[i][col + "_diff"] = diffstr(pub, g)
                out[i].setdefault("held_at_bound", "")
                if held:
                    out[i]["held_at_bound"] += (";" if out[i]["held_at_bound"] else "") + col
    # --- binary and categorical columns (one uniform each)
    def cat(col, grp, draws, fn):
        nonlocal cat_ok, cat_n
        for k, i in enumerate(where[grp]):
            exp = fn(draws[k])
            ok = exp == rows[i][col]
            cat_n += 1
            cat_ok += ok
            if not ok:
                fails.append((rows[i]["Patient_ID"], col, rows[i][col], exp))
            out[i][col + "_published"] = rows[i][col]
            out[i][col + "_generated"] = exp
            out[i][col + "_diff"] = ""
            out[i][col + "_draw"] = repr(float(draws[k]))

    cat("Sex", "AKI", sex[0], lambda u: "Male" if u < SEX_MALE_AKI else "Female")
    cat("Sex", "Control", sex[1], lambda u: "Female" if u < SEX_FEMALE_CON else "Male")
    cat("Mortality_ICU", "AKI", mort, lambda u: "1" if u >= MORT_AKI else "0")
    cat("Sepsis", "AKI", sepsis[0], lambda u: "1" if u >= SEPSIS_AKI else "0")
    cat("Sepsis", "Control", sepsis[1], lambda u: "1" if u >= SEPSIS_CON else "0")
    for i in where["Control"]:                           # control mortality: constant 0, no draws, not claimed
        out[i]["Mortality_ICU_published"] = rows[i]["Mortality_ICU"]
        out[i]["Mortality_ICU_generated"] = ""
        out[i]["Mortality_ICU_diff"] = ""
        out[i]["Mortality_ICU_draw"] = ""
    cols = ["sheet_row", "Patient_ID", "Group"]
    for col in ("Age_days", "Gestational_age_weeks", "Birth_weight_g", "Sex", "ICU_days", "Hospital_days",
                "Mortality_ICU", "Sepsis"):
        cols += [col + s for s in ("_published", "_generated", "_diff")]
        if col in ("Sex", "Mortality_ICU", "Sepsis"):
            cols.append(col + "_draw")
    cols.append("held_at_bound")
    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, restval="")
        w.writeheader()
        w.writerows(out)
    for fl in fails[:20]:
        print("MISMATCH", fl)
    print(f"numeric (Age_days, Gestational_age_weeks, Birth_weight_g, ICU_days, Hospital_days): "
          f"{num_ok} of {num_n} cells reproduced ({held_n} of them held at a bound)")
    print(f"binary/categorical (Sex, Mortality_ICU in AKI, Sepsis): {cat_ok} of {cat_n} cells reproduced")
    tot_ok, tot_n = num_ok + cat_ok, num_n + cat_n
    print(f"{tot_ok} of {tot_n} cells reproduced by R set.seed({SEED}) (Mersenne Twister; rnorm and uniform draws)")
    return 0 if tot_ok == tot_n else 1


if __name__ == "__main__":
    sys.exit(main())
