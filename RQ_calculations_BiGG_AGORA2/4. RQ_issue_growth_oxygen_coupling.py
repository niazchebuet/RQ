# ============================================================
# Collection-wide test of growth-oxygen coupling.
#
# For every AGORA2 model that fails the RQ screen, compute max
# growth with oxygen available and with oxygen removed. A model
# whose growth does not benefit from oxygen is DECOUPLED: it
# respires on paper yet ignores oxygen, the signature of the
# CO2/O2 decoupling. Reported per model and rolled up per genus.
#
# INPUT : GEM_screening_data.xlsx  (to pick failing models)
#         AGORA2.zip               (the model files)
# OUTPUT: oxygen_coupling.xlsx
#
# RESUMABLE: rerun to continue; done models are skipped.
# ============================================================

import os
import uuid
import shutil
import tempfile
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import cobra
from stream_unzip import stream_unzip
import memote.support.helpers as memote_helpers

HERE = os.path.dirname(os.path.abspath(__file__))
SCREEN_FILE = os.path.join(HERE, "GEM_screening_data.xlsx")
AGORA_ZIP = os.path.join(HERE, "AGORA2.zip")
OUTPUT_FILE = os.path.join(HERE, "oxygen_coupling.xlsx")

SOLVER = "gurobi"
GLUCOSE_UPTAKE = 1.0
O2_CAP = 20.0                 # oxygen available condition
RQ_FAIL_THRESHOLD = 1.5       # models above this in the screen are "failing"
BENEFIT_TOL = 1e-3            # growth gain below this fraction = decoupled
SAVE_EVERY = 25

COLUMNS = ["Model", "genus", "growth_aerobic", "growth_anaerobic",
           "o2_benefit_frac", "coupling"]


def find_exchange(model, met_base):
    for r in model.exchanges:
        if len(r.metabolites) == 1:
            met = next(iter(r.metabolites))
            if met.id.split("[")[0] == met_base:
                return r
    return None


def find_biomass(model):

    try:
        candidates = memote_helpers.find_biomass_reaction(model)
    except Exception:
        candidates = []

    buzzwords = ("bio1", "biomass", "growth")

    def has_buzzword(r):
        text = r.id.lower() + " " + (r.name or "").lower()
        return any(x in text for x in buzzwords)

    preferred = [r for r in candidates if has_buzzword(r)]
    if preferred:
        return preferred[0]

    direct_hits = [r for r in model.reactions if has_buzzword(r)]
    if direct_hits:
        direct_hits.sort(key=lambda r: -len(r.metabolites))
        return direct_hits[0]

    return candidates[0] if candidates else None


def evaluate(path, name):
    row = {c: None for c in COLUMNS}
    row["Model"] = name
    row["genus"] = name.split("_")[0]
    try:
        m = cobra.io.read_sbml_model(path)
    except Exception as e:
        return None, f"read failed: {e}"
    try:
        m.solver = SOLVER
    except Exception:
        pass

    glc = find_exchange(m, "glc_D") or find_exchange(m, "glc__D")
    o2 = find_exchange(m, "o2")
    if glc is None or o2 is None:
        return None, "glucose or oxygen exchange not found"
    bm = find_biomass(m)
    if bm is None:
        return None, "biomass not found"

    # aerobic protocol: glucose supplied, inorganic carbon uptake blocked
    glc.bounds = (-GLUCOSE_UPTAKE, -GLUCOSE_UPTAKE)
    for base in ("co2", "hco3", "co3"):
        e = find_exchange(m, base)
        if e:
            e.lower_bound = 0

    def maxgrowth(o2_cap):
        o2.lower_bound = -o2_cap
        if o2.upper_bound < 0:
            o2.upper_bound = 0
        m.objective = bm
        s = m.optimize()
        return s.objective_value if s.status == "optimal" else np.nan

    g_aer = maxgrowth(O2_CAP)
    g_ana = maxgrowth(0.0)
    if not np.isfinite(g_aer) or g_aer <= 1e-9:
        return None, "no aerobic growth"

    benefit = (g_aer - g_ana) / g_aer
    row["growth_aerobic"] = round(float(g_aer), 4)
    row["growth_anaerobic"] = round(float(g_ana), 4)
    row["o2_benefit_frac"] = round(float(benefit), 4)
    row["coupling"] = "decoupled" if benefit <= BENEFIT_TOL else "coupled"
    return row, None


def failing_models():
    d = pd.read_excel(SCREEN_FILE)
    d = d[d["Source"] == "AGORA2"]
    d = d[d["RQ_max"] > RQ_FAIL_THRESHOLD]
    names = {}
    for n in d["Model"].astype(str):
        clean = n.split(":", 1)[1] if ":" in n else n
        base = clean if clean.endswith(".xml") else clean + ".xml"
        names[base] = clean.replace(".xml", "")
    return names


def load_done():
    if not os.path.exists(OUTPUT_FILE):
        return [], set()
    df = pd.read_excel(OUTPUT_FILE)
    return df.to_dict("records"), set(df["Model"])


def save(rows):
    pd.DataFrame(rows, columns=COLUMNS).to_excel(OUTPUT_FILE, index=False)


def main():
    targets = failing_models()
    print(f"failing AGORA2 models to test: {len(targets)}")

    results, done = load_done()
    targets = {f: n for f, n in targets.items() if n not in done}
    print(f"remaining: {len(targets)}")

    since = 0
    tmp = tempfile.mkdtemp(prefix="oxsweep_")
    try:
        with open(AGORA_ZIP, "rb") as zf:
            for fn, _sz, chunks in stream_unzip(zf):
                if isinstance(fn, bytes):
                    fn = fn.decode("utf-8", "replace")
                base = os.path.basename(fn)
                if base not in targets:
                    for _ in chunks:
                        pass
                    continue
                name = targets[base]
                p = os.path.join(tmp, f"{uuid.uuid4().hex}_{base}")
                with open(p, "wb") as out:
                    for ch in chunks:
                        out.write(ch)
                row, reason = evaluate(p, name)
                os.remove(p)
                if row is not None:
                    results.append(row)
                    since += 1
                    print(f"{name}: {row['coupling']} "
                          f"(benefit {row['o2_benefit_frac']})", flush=True)
                    if since >= SAVE_EVERY:
                        save(results)
                        since = 0
                else:
                    print(f"{name}: skipped ({reason})", flush=True)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
        save(results)

    df = pd.DataFrame(results, columns=COLUMNS)
    print(f"\nsaved {len(df)} rows to {OUTPUT_FILE}")
    if len(df):
        dec = (df["coupling"] == "decoupled").mean()
        print(f"decoupled fraction: {dec:.1%}")


if __name__ == "__main__":
    main()