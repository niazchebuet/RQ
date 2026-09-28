# ============================================================
# stat_analysis.py
# Statistics for the RQ screening manuscript.
#   1. RQ minimum and maximum, BiGG vs AGORA2  (Mann-Whitney U)
#   2. Models reaching the CO2 ceiling         (Fisher exact)
#   3. RQ vs mass/charge balance fraction      (Spearman rho,
#      bootstrap 95% CI, per collection, min and max)
# INPUT : GEM_screening_data.xlsx
# OUTPUT: stat_analysis_results.xlsx
# ============================================================

import numpy as np
import pandas as pd
from scipy import stats

INPUT_FILE = "GEM_screening_data.xlsx"
OUTPUT_FILE = "stat_analysis_results.xlsx"
CEILING = 999.0          # CO2 export at or above this counts as "at ceiling"
N_BOOT = 10000
SEED = 0

rng = np.random.default_rng(SEED)


def load():
    d = pd.read_excel(INPUT_FILE)
    d = d[d["RQ_min"].notna() & d["RQ_max"].notna()].copy()
    return d


def valid_balance(d):
    v = d[(d["N_reactions_checked"] > 0)
          & d["N_mass_balanced"].notna()
          & d["N_charge_balanced"].notna()].copy()
    v["massf"] = v["N_mass_balanced"] / v["N_reactions_checked"]
    v["chargef"] = v["N_charge_balanced"] / v["N_reactions_checked"]
    return v


def boot_spearman(x, y, n=N_BOOT):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    rho = stats.spearmanr(x, y).correlation
    p = stats.spearmanr(x, y).pvalue
    idx = np.arange(len(x))
    bs = []
    for _ in range(n):
        s = rng.choice(idx, len(idx), replace=True)
        if np.std(x[s]) == 0 or np.std(y[s]) == 0:
            continue
        bs.append(stats.spearmanr(x[s], y[s]).correlation)
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return rho, lo, hi, p


def collection_comparison(d):
    rows = []
    for rq in ["RQ_min", "RQ_max"]:
        b = d.loc[d["Source"] == "BiGG", rq].dropna()
        a = d.loc[d["Source"] == "AGORA2", rq].dropna()
        u, p = stats.mannwhitneyu(b, a, alternative="two-sided")
        rows.append({"Comparison": f"BiGG vs AGORA2, {rq}",
                     "Test": "Mann-Whitney U", "Statistic": u,
                     "p_value": p, "n_BiGG": len(b), "n_AGORA2": len(a)})
    return pd.DataFrame(rows)


def ceiling_test(d):
    counts, totals = {}, {}
    for src in ["BiGG", "AGORA2"]:
        sub = d[d["Source"] == src]
        totals[src] = len(sub)
        counts[src] = int((sub["CO2_at_CO2max"] >= CEILING).sum())
    table = [[counts["BiGG"], totals["BiGG"] - counts["BiGG"]],
             [counts["AGORA2"], totals["AGORA2"] - counts["AGORA2"]]]
    odds, p = stats.fisher_exact(table)
    return pd.DataFrame([{
        "Comparison": "Models reaching CO2 ceiling, BiGG vs AGORA2",
        "Test": "Fisher exact", "odds_ratio": odds, "p_value": p,
        "BiGG": f"{counts['BiGG']}/{totals['BiGG']}",
        "AGORA2": f"{counts['AGORA2']}/{totals['AGORA2']}"}])


def independence(v):
    rows = []
    for src in ["BiGG", "AGORA2"]:
        s = v[v["Source"] == src]
        for bal, label in [("massf", "mass-balanced fraction"),
                           ("chargef", "charge-balanced fraction")]:
            for rq in ["RQ_min", "RQ_max"]:
                rho, lo, hi, p = boot_spearman(s[bal], s[rq])
                rows.append({"Source": src, "n": len(s),
                             "x": label, "y": rq, "rho": round(rho, 3),
                             "CI_low": round(lo, 3), "CI_high": round(hi, 3),
                             "p_value": p,
                             "r2_percent": round(100 * rho ** 2, 2)})
    return pd.DataFrame(rows)


def main():
    d = load()
    v = valid_balance(d)
    comp = collection_comparison(d)
    ceil = ceiling_test(d)
    indep = independence(v)

    with pd.ExcelWriter(OUTPUT_FILE) as w:
        comp.to_excel(w, sheet_name="RQ_comparison", index=False)
        ceil.to_excel(w, sheet_name="CO2_ceiling", index=False)
        indep.to_excel(w, sheet_name="RQ_vs_balance", index=False)

    print("=== RQ comparison ===")
    print(comp.to_string(index=False))
    print("\n=== CO2 ceiling ===")
    print(ceil.to_string(index=False))
    print("\n=== RQ vs balance (independence) ===")
    print(indep.to_string(index=False))
    print(f"\nSaved to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()