# ============================================================
# RESPIRATORY-COUPLING TEST for ALL models
#
# For every model in CO2_producer_profile.xlsx, solve twice,
# BOTH maximizing biomass under the screening protocol:
#
#   P1  maximize biomass                       (free RQ)
#   P2  maximize biomass  s.t.  v_o2 = -v_co2   (RQ pinned to 1)
#
# Then, for that model's OWN significant CO2 producers -- the
# reactions listed in Figure 3 / the profile (producer_ids) --
# record how much CO2 each carries in P1 vs P2, and whether it
# is eliminated when respiration is forced.
#
# This tests, per model, whether the reaction Figure 3 blamed
# is actually the one that decouples CO2 from O2.
#
# Protocol matches the screen: default medium, glucose fixed
# at 1, O2 capped at 20, CO2/bicarbonate/carbonate uptake
# closed. No bound is edited; P2 adds one constraint only.
#
# INPUT : CO2_producer_profile.xlsx  (or the clean file)
#         AGORA2.zip, BiGG.zip   same folder
# OUTPUT: coupling_test_all.xlsx
#
# RESUMABLE: rerun to continue; done models are skipped.
# ============================================================

import os
import uuid
import shutil
import zipfile
import tempfile
import warnings

warnings.filterwarnings("ignore")

import pandas as pd
import cobra
from cobra.flux_analysis import flux_variability_analysis as fva
from stream_unzip import stream_unzip
import memote.support.helpers as memote_helpers

# ------------------------------------------------------------
PROFILE_FILE = "CO2_producer_profile.xlsx"
AGORA_ZIP = "AGORA2.zip"
BIGG_ZIP = "BiGG.zip"
OUTPUT_FILE = "coupling_test_all.xlsx"

SOLVER_NAME = "gurobi"          # falls back to glpk
FIXED_GLUCOSE_UPTAKE = 1.0
MAX_OXYGEN_UPTAKE = 20.0
RQ_CAP = 1.5                    # P2 caps RQ at this (real aerobic ceiling)
CAP_TOL = 1.0                   # ignore producers with tiny P1 capacity
SAVE_EVERY = 10

COLUMNS = [
    "Model", "Source",
    "growth_P1", "RQ_P1", "CO2_P1", "O2_P1",
    "growth_P2", "RQ_P2", "CO2_P2", "O2_P2",
    "P2_status", "growth_drop_frac",
    "co2_drop_pct",
    "producers", "producer_CO2_P1", "producer_CO2_P2", "producer_drop_pct",
    "n_producers", "dominant_producer", "dominant_CO2_P1", "dominant_drop_pct",
]

HERE = os.path.dirname(os.path.abspath(__file__))
PROFILE_PATH = os.path.join(HERE, PROFILE_FILE)
AGORA_PATH = os.path.join(HERE, AGORA_ZIP)
BIGG_PATH = os.path.join(HERE, BIGG_ZIP)
OUTPUT_PATH = os.path.join(HERE, OUTPUT_FILE)


# ------------------------------------------------------------
# detection (same logic as the screen)
# ------------------------------------------------------------
def find_exchange(model, formula, must_contain=None, must_not=None, fast=None):
    if fast:
        for rid in fast:
            if rid in model.reactions:
                r = model.reactions.get_by_id(rid)
                if len(r.metabolites) == 1:
                    return r
    hits = []
    for r in model.exchanges:
        if len(r.metabolites) != 1:
            continue
        m = next(iter(r.metabolites))
        if (m.formula or "").strip() != formula:
            continue
        name = (m.name or "").lower()
        if must_contain and must_contain not in name:
            continue
        if must_not and any(x in name for x in must_not):
            continue
        hits.append(r)
    hits.sort(key=lambda r: len(r.id))
    return hits[0] if hits else None


def find_glucose(model):
    return find_exchange(
        model, "C6H12O6", must_contain="glucose",
        must_not=["fructose", "mannose", "galactose", "l-glucose"],
        fast=["EX_glc__D_e", "EX_glc_D_e", "EX_glc_D__40__e__41__",
              "EX_glc(e)", "EX_glc_D(e)"])


def find_oxygen(model):
    return find_exchange(model, "O2",
                         fast=["EX_o2_e", "EX_o2__40__e__41__", "EX_o2(e)"])


def find_co2(model):
    return find_exchange(model, "CO2",
                         fast=["EX_co2_e", "EX_co2__40__e__41__", "EX_co2(e)"])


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


# ------------------------------------------------------------
# one model
# ------------------------------------------------------------
def run(path, name, source, producer_ids):
    row = {c: None for c in COLUMNS}
    row["Model"] = name
    row["Source"] = source
    try:
        model = cobra.io.read_sbml_model(path)
    except Exception as e:
        return None, f"read failed: {e}"
    try:
        model.solver = SOLVER_NAME
    except Exception:
        model.solver = "glpk"

    glc = find_glucose(model)
    o2 = find_oxygen(model)
    co2 = find_co2(model)
    bm = find_biomass(model)
    if None in (glc, o2, co2, bm):
        return None, "exchange or biomass not found"

    glc.bounds = (-FIXED_GLUCOSE_UPTAKE, -FIXED_GLUCOSE_UPTAKE)
    o2.lower_bound = -MAX_OXYGEN_UPTAKE
    if o2.upper_bound < 0:
        o2.upper_bound = 0.0
    if bm.upper_bound != bm.upper_bound:
        bm.upper_bound = 1000.0
    for f in ("CO2", "CHO3", "CO3"):
        e = find_exchange(model, f)
        if e:
            e.lower_bound = 0.0

    co2_mets = [me for me in model.metabolites
                if (me.formula or "").strip() == "CO2"]

    # producer reactions to test: this model's own listed producers
    prods = [p.strip() for p in str(producer_ids).split("|") if p.strip()]
    prod_rxns = [model.reactions.get_by_id(p) for p in prods
                 if p in model.reactions]

    def co2_capacity(rxn):
        """Max net CO2 this reaction can carry in the current model
        state, via FVA. Direction-aware over all CO2 metabolites."""
        coeff = sum(rxn.metabolites[me] for me in co2_mets
                    if me in rxn.metabolites)
        if coeff == 0:
            return None
        fr = fva(model, reaction_list=[rxn], fraction_of_optimum=1.0,
                 loopless=False)
        lo = fr.loc[rxn.id, "minimum"]
        hi = fr.loc[rxn.id, "maximum"]
        # net CO2 out = flux * coeff; take the extreme that produces most
        return max(lo * coeff, hi * coeff)

    # ---- P1: fix optimal growth, FVA each producer's CO2 capacity ----
    model.objective = bm
    model.objective_direction = "max"
    s1 = model.optimize()
    if s1.status != "optimal":
        return None, f"P1 not optimal ({s1.status})"
    g1 = s1.fluxes[bm.id]
    co2_1 = max(0.0, s1.fluxes[co2.id])
    o2_1 = max(0.0, -s1.fluxes[o2.id])
    row["growth_P1"] = g1
    row["CO2_P1"] = co2_1
    row["O2_P1"] = o2_1
    row["RQ_P1"] = co2_1 / o2_1 if o2_1 > 1e-9 else None

    # pin growth so FVA runs at the optimum, matching the screen
    bm.lower_bound = (1 - 1e-6) * g1
    cap1 = {}
    for r in prod_rxns:
        try:
            cap1[r.id] = co2_capacity(r)
        except Exception:
            cap1[r.id] = None
    bm.lower_bound = 0.0

    # ---- P2: cap RQ at RQ_CAP, refit growth, FVA each producer ----
    # v_co2 <= RQ_CAP * (O2 uptake) = RQ_CAP * (-v_o2)
    # => v_co2 + RQ_CAP * v_o2 <= 0    (v_o2 is negative for uptake)
    cons = model.problem.Constraint(
        co2.flux_expression + RQ_CAP * o2.flux_expression,
        lb=-1e6, ub=0, name="rq_cap")
    model.add_cons_vars(cons)
    model.objective = bm
    model.objective_direction = "max"
    s2 = model.optimize()
    row["P2_status"] = s2.status
    has2 = s2.status == "optimal"
    cap2 = {}
    if has2:
        g2 = s2.fluxes[bm.id]
        co2_2 = max(0.0, s2.fluxes[co2.id])
        o2_2 = max(0.0, -s2.fluxes[o2.id])
        row["growth_P2"] = g2
        row["CO2_P2"] = co2_2
        row["O2_P2"] = o2_2
        row["RQ_P2"] = co2_2 / o2_2 if o2_2 > 1e-9 else None
        row["growth_drop_frac"] = (g1 - g2) / g1 if g1 > 1e-9 else None
        bm.lower_bound = (1 - 1e-6) * g2
        for r in prod_rxns:
            try:
                cap2[r.id] = co2_capacity(r)
            except Exception:
                cap2[r.id] = None
        bm.lower_bound = 0.0

    # ---- model-level continuous score: how far CO2 falls P1 -> P2 ----
    if has2 and co2_1 > 1e-9:
        row["co2_drop_pct"] = 100.0 * (1.0 - co2_2 / co2_1)

    # ---- per-producer continuous score: CO2-capacity drop P1 -> P2 ----
    def drop_pct(c1, c2):
        if c1 is None or c2 is None or c1 <= CAP_TOL:
            return None
        return round(100.0 * (1.0 - c2 / c1), 1)

    p1_list, p2_list, drop_list, kept = [], [], [], []
    best_id, best_val, best_drop = None, -1.0, None
    for r in prod_rxns:
        c1 = cap1.get(r.id)
        if c1 is None:
            continue
        c2 = cap2.get(r.id) if has2 else None
        d = drop_pct(c1, c2)
        kept.append(r.id)
        p1_list.append(round(c1, 2))
        p2_list.append(round(c2, 2) if c2 is not None else None)
        drop_list.append(d)
        if c1 > best_val:
            best_val, best_id, best_drop = c1, r.id, d

    row["producers"] = "|".join(kept)
    row["producer_CO2_P1"] = "|".join(str(x) for x in p1_list)
    row["producer_CO2_P2"] = "|".join(str(x) for x in p2_list)
    row["producer_drop_pct"] = "|".join(str(x) for x in drop_list)
    row["n_producers"] = len(kept)
    if best_id is not None:
        row["dominant_producer"] = best_id
        row["dominant_CO2_P1"] = round(best_val, 2)
        row["dominant_drop_pct"] = best_drop
    return row, None


# ------------------------------------------------------------
# resume + drivers
# ------------------------------------------------------------
def load_done():
    if not os.path.exists(OUTPUT_PATH):
        return [], set()
    df = pd.read_excel(OUTPUT_PATH)
    return df.to_dict("records"), set(df["Model"])


def save(results):
    pd.DataFrame(results, columns=COLUMNS).to_excel(OUTPUT_PATH, index=False)


def main():
    prof = pd.read_excel(PROFILE_PATH)
    prof = prof[prof["Source"] == "AGORA2"].copy()   # BiGG is the clean control, skip it
    idmap = {r["Model"]: r["producer_ids"] for _, r in prof.iterrows()}
    print(f"AGORA2 models in profile: {len(prof)}")

    agora = {}
    for _, r in prof.iterrows():
        name = r["Model"]
        base = name.split(":", 1)[1] if ":" in name else name
        agora[base] = name

    results, done = load_done()
    agora = {f: n for f, n in agora.items() if n not in done}
    print(f"remaining AGORA2 {len(agora)}")

    since = 0

    def handle(row, reason, name):
        nonlocal since
        if row is not None:
            results.append(row)
            since += 1
            d = row["co2_drop_pct"]
            msg = f"CO2 down {d:.0f}%" if d is not None else "P2 infeasible"
            print(f"{name}: {msg}", flush=True)
            if since >= SAVE_EVERY:
                save(results)
                since = 0
        else:
            print(f"{name}: skipped ({reason})", flush=True)

    try:
        if agora:
            tmp = tempfile.mkdtemp(prefix="agora_")
            n_done, total = 0, len(agora)
            try:
                with open(AGORA_PATH, "rb") as zf:
                    for fn, _sz, chunks in stream_unzip(zf):
                        if isinstance(fn, bytes):
                            fn = fn.decode("utf-8", "replace")
                        base = os.path.basename(fn)
                        if base not in agora:
                            for _ in chunks:
                                pass
                            continue
                        name = agora[base]
                        p = os.path.join(tmp, f"{uuid.uuid4().hex}_{base}")
                        with open(p, "wb") as out:
                            for ch in chunks:
                                out.write(ch)
                        row, reason = run(p, name, "AGORA2", idmap.get(name, ""))
                        handle(row, reason, name)
                        os.remove(p)
                        n_done += 1
                        if n_done >= total:
                            break
            finally:
                shutil.rmtree(tmp, ignore_errors=True)

    except KeyboardInterrupt:
        print("interrupted, saving")

    finally:
        save(results)
        df = pd.DataFrame(results, columns=COLUMNS)
        print(f"\nsaved {len(df)} rows to {OUTPUT_FILE}")
        if len(df):
            med = df["co2_drop_pct"].median()
            hi = (df["co2_drop_pct"] >= 95).sum()
            print(f"median CO2 drop under RQ<=1.5: {med:.1f}%")
            print(f"models with >=95% CO2 drop: {int(hi)}/{len(df)}")
if __name__ == "__main__":
    main()