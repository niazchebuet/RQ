# ============================================================
# AGORA2 + BiGG SCREEN -- LOOPLESS VERSION
#
# Reproduces GEM_screening_data.xlsx exactly, using the same
# model list (read from that file), same bounds, same medium
# handling -- the only difference is that CO2 min/max are
# computed with LOOPLESS FVA instead of two plain optimize()
# calls, to test whether thermodynamically infeasible loops
# are driving the extreme RQ values seen in the original run.
#
# SOLVER: Gurobi
#
# RESUMABLE:
#   If OUTPUT_FILE already exists, models already present in it
#   are skipped on restart. Safe to stop (Ctrl+C) and rerun.
#
# INPUT:
#   GEM_screening_data.xlsx   (your original screen output --
#                              supplies the exact model list)
#   BiGG.zip
#   AGORA2.zip
#
# OUTPUT:
#   GEM_screening_data_loopless.xlsx
# ============================================================

import os
import sys
import gzip
import uuid
import tempfile
import shutil
import zipfile

# ============================================================
# CHECK PACKAGES
# ============================================================

def check_package(import_name, package_name=None):
    if package_name is None:
        package_name = import_name
    try:
        __import__(import_name)
    except ImportError:
        print(f"\nERROR: {package_name} is not installed.")
        print(f"Install with: pip install {package_name}")
        sys.exit(1)


check_package("stream_unzip", "stream-unzip")
check_package("memote")
check_package("cobra")
check_package("pandas")
check_package("openpyxl")
check_package("gurobipy")

import pandas as pd
import cobra
import cobra.io.sbml as cobra_sbml
from cobra.flux_analysis import flux_variability_analysis
from cobra.flux_analysis.loopless import loopless_solution

from stream_unzip import stream_unzip

import memote.support.consistency_helpers as memote_con_helpers
import memote.support.helpers as memote_helpers

# ============================================================
# SETTINGS -- match the original screen exactly
# ============================================================

AGORA_ZIP = "AGORA2.zip"
BIGG_ZIP = "BiGG.zip"
SCREEN_FILE = "GEM_screening_data.xlsx"   # supplies the model list
OUTPUT_FILE = "GEM_screening_data_loopless.xlsx"

SOLVER_NAME = "gurobi"

FIXED_GLUCOSE_UPTAKE = 1.0
MAX_OXYGEN_UPTAKE = 20.0
GROWTH_FRACTION = 0.999
RQ_TOLERANCE = 1e-6

SAVE_EVERY = 5

SCRIPT_FOLDER = os.path.dirname(os.path.abspath(__file__))
AGORA_PATH = os.path.join(SCRIPT_FOLDER, AGORA_ZIP)
BIGG_PATH = os.path.join(SCRIPT_FOLDER, BIGG_ZIP)
SCREEN_PATH = os.path.join(SCRIPT_FOLDER, SCREEN_FILE)
OUTPUT_PATH = os.path.join(SCRIPT_FOLDER, OUTPUT_FILE)

# same columns as the original screen -- exact reproduction
COLUMNS = [
    "Model",
    "Source",

    "Growth_rate",
    "Glucose_consumption",

    "Oxygen_consumption_default",
    "CO2_production_default",
    "RQ_default",

    "O2_at_CO2min",
    "CO2_at_CO2min",
    "RQ_at_CO2min",

    "O2_at_CO2max",
    "CO2_at_CO2max",
    "RQ_at_CO2max",

    "RQ_min",
    "RQ_max",
    "RQ_range",
    "RQ_category",

    "Glucose_exchange_id",
    "Oxygen_exchange_id",
    "CO2_exchange_id",

    "N_reactions_checked",
    "N_mass_balanced",
    "N_charge_balanced",
    "N_both_balanced",

    "N_reactions_total",
    "N_metabolites_total",
    "N_genes_total",
]

# ============================================================
# ROBUST SBML LOADING (identical to original script)
# ============================================================

def read_sbml_robust(path):
    def _try_read(p):
        return cobra.io.read_sbml_model(p)

    try:
        return _try_read(path), None
    except Exception as first_error:
        cleaned_path = None
        try:
            with open(path, "rb") as fh:
                raw = fh.read()
            is_gzip = raw[:2] == b"\x1f\x8b"
            if is_gzip:
                raw = gzip.decompress(raw)
            had_bom = raw[:3] == b"\xef\xbb\xbf"
            if had_bom:
                raw = raw[3:]
            if is_gzip or had_bom:
                cleaned_path = os.path.join(
                    tempfile.gettempdir(),
                    f"cleaned_{uuid.uuid4().hex}.xml",
                )
                with open(cleaned_path, "wb") as fh:
                    fh.write(raw)
                try:
                    return _try_read(cleaned_path), None
                except Exception as e:
                    first_error = e
        except Exception:
            pass
        finally:
            if cleaned_path and os.path.exists(cleaned_path):
                try:
                    os.remove(cleaned_path)
                except Exception:
                    pass
        reason = f"{type(first_error).__name__}: {first_error}"
        return None, reason


# ============================================================
# BIOMASS DETECTION (identical to original script)
# ============================================================

def find_biomass_reaction(model):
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


# ============================================================
# EXCHANGE DETECTION (identical to original script)
# ============================================================

def find_exchange_by_metabolite(model, formula, name_must_contain=None,
                                 name_must_not_contain=None, fast_path_ids=None):
    if fast_path_ids:
        for rid in fast_path_ids:
            if rid in model.reactions:
                rxn = model.reactions.get_by_id(rid)
                if len(rxn.metabolites) == 1:
                    return rxn

    candidates = []
    for rxn in model.exchanges:
        if len(rxn.metabolites) != 1:
            continue
        met = next(iter(rxn.metabolites))
        if (met.formula or "").strip() != formula:
            continue
        name = (met.name or "").lower()
        if name_must_contain and name_must_contain not in name:
            continue
        if name_must_not_contain and any(x in name for x in name_must_not_contain):
            continue
        candidates.append(rxn)

    if not candidates:
        return None

    candidates.sort(key=lambda r: len(r.id))
    return candidates[0]


def find_glucose_exchange(model):
    return find_exchange_by_metabolite(
        model, formula="C6H12O6", name_must_contain="glucose",
        name_must_not_contain=["fructose", "mannose", "galactose", "l-glucose"],
        fast_path_ids=["EX_glc__D_e", "EX_glc_D_e", "EX_glc_D__40__e__41__",
                        "EX_glc(e)", "EX_glc_D(e)"],
    )


def find_oxygen_exchange(model):
    return find_exchange_by_metabolite(
        model, formula="O2",
        fast_path_ids=["EX_o2_e", "EX_o2__40__e__41__", "EX_o2(e)"],
    )


def find_co2_exchange(model):
    return find_exchange_by_metabolite(
        model, formula="CO2",
        fast_path_ids=["EX_co2_e", "EX_co2__40__e__41__", "EX_co2(e)"],
    )


# ============================================================
# MASS / CHARGE BALANCE (identical to original script)
# ============================================================

def count_mass_charge_balance(model):
    try:
        internal_rxns = memote_con_helpers.get_internals(model)
    except Exception:
        return 0, 0, 0, 0

    n_checked = len(internal_rxns)
    n_mass = 0
    n_charge = 0
    n_both = 0

    for r in internal_rxns:
        try:
            mass_ok = memote_con_helpers.is_mass_balanced(r)
        except Exception:
            mass_ok = False
        try:
            charge_ok = memote_con_helpers.is_charge_balanced(r)
        except Exception:
            charge_ok = False

        if mass_ok:
            n_mass += 1
        if charge_ok:
            n_charge += 1
        if mass_ok and charge_ok:
            n_both += 1

    return n_checked, n_mass, n_charge, n_both


# ============================================================
# SCREEN ONE MODEL -- LOOPLESS VERSION
# ============================================================

def screen_model_loopless(sbml_path, model_name, source):

    result = {c: None for c in COLUMNS}
    result["Model"] = model_name
    result["Source"] = source

    try:
        model, read_error = read_sbml_robust(sbml_path)
        if model is None:
            return None, f"SBML read failed: {read_error}"

        # --- use Gurobi ---
        model.solver = SOLVER_NAME

        result["N_reactions_total"] = len(model.reactions)
        result["N_metabolites_total"] = len(model.metabolites)
        result["N_genes_total"] = len(model.genes)

        n_checked, n_mass, n_charge, n_both = count_mass_charge_balance(model)
        result["N_reactions_checked"] = n_checked
        result["N_mass_balanced"] = n_mass
        result["N_charge_balanced"] = n_charge
        result["N_both_balanced"] = n_both

        biomass = find_biomass_reaction(model)
        if biomass is None:
            return None, "no biomass reaction found"

        glucose_rxn = find_glucose_exchange(model)
        if glucose_rxn is None:
            return None, "no glucose exchange reaction found"

        oxygen_rxn = find_oxygen_exchange(model)
        if oxygen_rxn is None:
            return None, "no oxygen exchange reaction found"

        co2_rxn = find_co2_exchange(model)
        if co2_rxn is None:
            return None, "no CO2 exchange reaction found"

        result["Glucose_exchange_id"] = glucose_rxn.id
        result["Oxygen_exchange_id"] = oxygen_rxn.id
        result["CO2_exchange_id"] = co2_rxn.id

        # keep model default medium (no changes needed, matches original)

        # force glucose = 1
        glucose_rxn.bounds = (-FIXED_GLUCOSE_UPTAKE, -FIXED_GLUCOSE_UPTAKE)

        # oxygen available up to 20
        oxygen_rxn.lower_bound = -MAX_OXYGEN_UPTAKE
        if oxygen_rxn.upper_bound < 0:
            oxygen_rxn.upper_bound = 0.0

        # maximize growth
        model.objective = biomass
        model.objective_direction = "max"

        sol1 = model.optimize()
        if sol1.status != "optimal" or sol1.objective_value is None:
            return None, f"growth optimization not optimal (status={sol1.status})"

        mu_max = float(sol1.objective_value)
        if mu_max <= 1e-9:
            return None, f"growth rate too low ({mu_max})"

        result["Growth_rate"] = mu_max
        result["Glucose_consumption"] = FIXED_GLUCOSE_UPTAKE

        # default RQ (same as original -- plain optimal solution, not loopless)
        o2_default = max(0.0, -float(sol1.fluxes[oxygen_rxn.id]))
        co2_default = max(0.0, float(sol1.fluxes[co2_rxn.id]))

        result["Oxygen_consumption_default"] = o2_default
        result["CO2_production_default"] = co2_default

        if o2_default > 1e-9:
            result["RQ_default"] = co2_default / o2_default

        # fix growth at 99.9% of maximum
        biomass.lower_bound = GROWTH_FRACTION * mu_max
        if biomass.upper_bound < biomass.lower_bound:
            biomass.upper_bound = biomass.lower_bound

        # --------------------------------------------------
        # LOOPLESS FVA for CO2 min/max
        # (replaces the two plain optimize() calls used in
        # the original screen)
        # --------------------------------------------------
        fva_result = flux_variability_analysis(
            model,
            reaction_list=[co2_rxn],
            loopless=True,
            fraction_of_optimum=0.0,
        )

        co2_min = max(0.0, float(fva_result.loc[co2_rxn.id, "minimum"]))
        co2_max = max(0.0, float(fva_result.loc[co2_rxn.id, "maximum"]))

        co2_original_bounds = co2_rxn.bounds

        # get a loopless O2 flux consistent with each CO2 extreme
        o2_min = None
        o2_max = None

        co2_rxn.bounds = (co2_min, co2_min)
        try:
            ll_sol_min = loopless_solution(model)
            o2_min = max(0.0, -float(ll_sol_min.fluxes[oxygen_rxn.id]))
        except Exception:
            o2_min = None
        co2_rxn.bounds = co2_original_bounds

        co2_rxn.bounds = (co2_max, co2_max)
        try:
            ll_sol_max = loopless_solution(model)
            o2_max = max(0.0, -float(ll_sol_max.fluxes[oxygen_rxn.id]))
        except Exception:
            o2_max = None
        co2_rxn.bounds = co2_original_bounds

        result["O2_at_CO2min"] = o2_min
        result["CO2_at_CO2min"] = co2_min
        result["RQ_at_CO2min"] = (
            co2_min / o2_min if o2_min and o2_min > 1e-9 else None
        )

        result["O2_at_CO2max"] = o2_max
        result["CO2_at_CO2max"] = co2_max
        result["RQ_at_CO2max"] = (
            co2_max / o2_max if o2_max and o2_max > 1e-9 else None
        )

        candidates = [
            x for x in (result["RQ_at_CO2min"], result["RQ_at_CO2max"])
            if x is not None
        ]

        if not candidates:
            return None, "no valid O2 flux at either CO2 min or CO2 max"

        rq_min = min(candidates)
        rq_max = max(candidates)

        result["RQ_min"] = rq_min
        result["RQ_max"] = rq_max
        result["RQ_range"] = rq_max - rq_min

        if rq_min > (1.0 + RQ_TOLERANCE):
            result["RQ_category"] = "always_above_1"
        elif rq_max < (1.0 - RQ_TOLERANCE):
            result["RQ_category"] = "always_below_1"
        else:
            result["RQ_category"] = "spans_1"

        return result, None

    except Exception as e:
        return None, f"{type(e).__name__}: {e}"


# ============================================================
# SAVE / LOAD (for resume)
# ============================================================

def save_results(results):
    df = pd.DataFrame(results, columns=COLUMNS)
    df.to_excel(OUTPUT_PATH, index=False)
    return df


def load_existing_results():
    """Returns (results_list, set_of_already_done_model_names)."""
    if not os.path.exists(OUTPUT_PATH):
        return [], set()
    try:
        df = pd.read_excel(OUTPUT_PATH)
    except Exception as e:
        print(f"WARNING: could not read existing {OUTPUT_FILE} ({e}); starting fresh.")
        return [], set()
    results = df.to_dict("records")
    done_models = set(df["Model"].tolist())
    print(f"RESUME: found {len(results)} models already completed in {OUTPUT_FILE}")
    return results, done_models


# ============================================================
# MAIN
# ============================================================

def main():
    print()
    print("=" * 70)
    print("LOOPLESS REPRODUCTION OF GEM_screening_data.xlsx")
    print("=" * 70)
    print(f"Solver: {SOLVER_NAME}")

    if not os.path.exists(SCREEN_PATH):
        raise FileNotFoundError(f"Could not find:\n{SCREEN_PATH}")
    if not os.path.exists(AGORA_PATH):
        raise FileNotFoundError(f"Could not find:\n{AGORA_PATH}")
    if not os.path.exists(BIGG_PATH):
        raise FileNotFoundError(f"Could not find:\n{BIGG_PATH}")

    screen_df = pd.read_excel(SCREEN_PATH)
    print(f"Models in original screen: {len(screen_df)}")

    # target: filename inside zip -> (Source, full Model name)
    bigg_targets = {}
    agora_targets = {}

    for _, row in screen_df.iterrows():
        full_name = row["Model"]
        source = row["Source"]
        filename = full_name.split(":", 1)[1]
        if source == "BiGG":
            bigg_targets[filename] = full_name
        elif source == "AGORA2":
            agora_targets[filename] = full_name

    print(f"BiGG targets: {len(bigg_targets)}")
    print(f"AGORA2 targets: {len(agora_targets)}")

    # ------------------------------------------------------
    # RESUME
    # ------------------------------------------------------
    results, done_models = load_existing_results()

    bigg_remaining = {f: n for f, n in bigg_targets.items() if n not in done_models}
    agora_remaining = {f: n for f, n in agora_targets.items() if n not in done_models}

    print(f"BiGG remaining: {len(bigg_remaining)}")
    print(f"AGORA2 remaining: {len(agora_remaining)}")
    print()

    since_last_save = 0

    def handle_result(result, reason, model_name, idx, total, source):
        nonlocal since_last_save
        if result is not None:
            results.append(result)
            since_last_save += 1
            print(
                f"[{source} {idx}/{total}] {model_name} | "
                f"RQ_default={result['RQ_default']} | "
                f"RQ=[{result['RQ_min']}, {result['RQ_max']}] | "
                f"{result['RQ_category']}",
                flush=True,
            )
            if since_last_save >= SAVE_EVERY:
                save_results(results)
                since_last_save = 0
                print(f">>> Excel updated ({len(results)} models total)", flush=True)
        else:
            print(f"[{source} {idx}/{total}] {model_name} | NOT QUALIFIED ({reason})", flush=True)

    try:
        # ----------------------------------------------------
        # BiGG (random access via zipfile, like the original)
        # ----------------------------------------------------
        if bigg_remaining:
            print("=" * 70)
            print("PROCESSING BiGG")
            print("=" * 70)

            temp_dir = tempfile.mkdtemp(prefix="bigg_loopless_")
            try:
                with zipfile.ZipFile(BIGG_PATH, "r") as z:
                    namelist = {os.path.basename(n): n for n in z.namelist()}
                    idx = 0
                    total = len(bigg_remaining)
                    for base_filename, full_model_name in bigg_remaining.items():
                        idx += 1
                        zip_entry = namelist.get(base_filename)
                        if zip_entry is None:
                            print(f"[BiGG {idx}/{total}] {full_model_name} | "
                                  f"FILE NOT FOUND IN ZIP")
                            continue

                        temp_path = os.path.join(
                            temp_dir, f"{uuid.uuid4().hex}_{base_filename}"
                        )
                        try:
                            with z.open(zip_entry) as src, open(temp_path, "wb") as dst:
                                shutil.copyfileobj(src, dst)

                            result, reason = screen_model_loopless(
                                temp_path, full_model_name, "BiGG"
                            )
                            handle_result(result, reason, full_model_name, idx, total, "BiGG")

                        except Exception as e:
                            print(f"[BiGG {idx}/{total}] FAILED: {full_model_name} | {e}")
                        finally:
                            try:
                                if os.path.exists(temp_path):
                                    os.remove(temp_path)
                            except Exception:
                                pass
            finally:
                shutil.rmtree(temp_dir, ignore_errors=True)

        # ----------------------------------------------------
        # AGORA2 (streaming via stream_unzip, like the original)
        # ----------------------------------------------------
        if agora_remaining:
            print()
            print("=" * 70)
            print("PROCESSING AGORA2")
            print("=" * 70)

            temp_dir = tempfile.mkdtemp(prefix="agora2_loopless_")
            idx = 0
            total = len(agora_remaining)
            try:
                with open(AGORA_PATH, "rb") as zip_file:
                    for filename, file_size, file_chunks in stream_unzip(zip_file):

                        if isinstance(filename, bytes):
                            filename = filename.decode("utf-8", errors="replace")

                        base_filename = os.path.basename(filename)

                        if base_filename not in agora_remaining:
                            for chunk in file_chunks:
                                pass
                            continue

                        idx += 1
                        full_model_name = agora_remaining[base_filename]

                        temp_path = os.path.join(
                            temp_dir, f"{uuid.uuid4().hex}_{base_filename}"
                        )
                        try:
                            with open(temp_path, "wb") as output_file:
                                for chunk in file_chunks:
                                    output_file.write(chunk)

                            result, reason = screen_model_loopless(
                                temp_path, full_model_name, "AGORA2"
                            )
                            handle_result(result, reason, full_model_name, idx, total, "AGORA2")

                        except Exception as e:
                            print(f"[AGORA2 {idx}/{total}] FAILED: {full_model_name} | {e}")
                        finally:
                            try:
                                if os.path.exists(temp_path):
                                    os.remove(temp_path)
                            except Exception:
                                pass

                        if idx >= total:
                            break
            finally:
                shutil.rmtree(temp_dir, ignore_errors=True)

    except KeyboardInterrupt:
        print()
        print("Interrupted by user. Saving progress before exit...")

    finally:
        df = save_results(results)
        print()
        print("=" * 70)
        print("PROGRESS SAVED")
        print("=" * 70)
        print(f"Total models completed so far: {len(df)}")
        if len(df) > 0:
            print()
            print("RQ categories:")
            print(df["RQ_category"].value_counts())
            print()
            print("Models by source:")
            print(df["Source"].value_counts())
        print()
        print(f"Output saved to: {OUTPUT_PATH}")
        print()
        print("Rerun the script to resume from where you left off.")
        print("DONE.")


if __name__ == "__main__":
    main()