# ============================================================
# CO2 PRODUCER PROFILING for AGORA2 and BiGG
#
# For every model, on its default medium:
#
#   glucose fixed at 1 mmol / gDW / h
#   O2 capped at 20
#   CO2, bicarbonate, carbonate uptake closed
#   biomass pinned at 0.999 of maximum growth
#
# Steps:
#   1. Measure RQ_min and RQ_max (pFBA at each extreme)
#      before any modification.
#   2. Solve CO2 maximisation and run pFBA at CO2_max to
#      get a unique flux distribution.
#   3. Record every internal reaction whose per-flux CO2
#      output is at least 5% of CO2_max at that solution.
#
# One row per model. Columns include RQ_min, RQ_max, CO2_max,
# and pipe-delimited lists of reaction ids, names and their
# CO2 flux at CO2_max.
#
# Models where RQ is undefined (no O2 uptake at either extreme)
# are skipped so the Excel stays clean.
#
# INPUT : AGORA2.zip and BiGG.zip in the same folder
# OUTPUT: CO2_producer_profile.xlsx
# ============================================================

import os
import re
import sys
import uuid
import shutil
import tempfile
import warnings

warnings.filterwarnings("ignore")

try:
    import cobra
    import pandas as pd
    from cobra.flux_analysis import pfba
    from stream_unzip import stream_unzip
    import memote.support.helpers as memote_helpers
except ImportError as e:
    print("Missing package:", e)
    print("pip install cobra pandas openpyxl stream-unzip memote")
    sys.exit(1)


# ============================================================
# SETTINGS
# ============================================================

SOURCES = [
    ("BiGG",   "BiGG.zip"),
    ("AGORA2", "AGORA2.zip"),
]

OUTPUT_FILE = "CO2_producer_profile.xlsx"

FIXED_GLUCOSE_UPTAKE = 1.0
MAX_OXYGEN_UPTAKE = 20.0
GROWTH_FRACTION = 0.999

# threshold: a reaction is a "significant CO2 producer" if it
# carries at least this fraction of CO2_max at the CO2_max
# pFBA solution
SIGNIFICANT_FRACTION = 0.05

FLUX_ZERO = 1e-6
SAVE_EVERY = 10

INORGANIC_CARBON = {"co2", "hco3", "co3"}

SCRIPT_FOLDER = os.path.dirname(os.path.abspath(__file__))
OUTPUT_PATH = os.path.join(SCRIPT_FOLDER, OUTPUT_FILE)


# ============================================================
# HELPERS
# ============================================================

def strip_exchange_id(reaction_id):

    text = reaction_id

    for prefix in ("EX_", "Ex_", "ex_"):

        if text.startswith(prefix):
            text = text[len(prefix):]

    text = text.replace("(e)", "")
    text = text.replace("[e]", "")
    text = text.replace("__40__e__41__", "")

    if text.endswith("_e"):
        text = text[:-2]

    return text


def find_exchange(model, formula, fast_ids, must_contain=None,
                  must_not_contain=None):

    for rid in fast_ids:

        if rid in model.reactions:

            reaction = model.reactions.get_by_id(rid)

            if len(reaction.metabolites) == 1:
                return reaction

    hits = []

    for reaction in model.exchanges:

        if len(reaction.metabolites) != 1:
            continue

        metabolite = next(iter(reaction.metabolites))

        if (metabolite.formula or "").strip() != formula:
            continue

        name = (metabolite.name or "").lower()

        if must_contain and must_contain not in name:
            continue

        if must_not_contain and any(x in name for x in must_not_contain):
            continue

        hits.append(reaction)

    if not hits:
        return None

    hits.sort(key=lambda r: len(r.id))

    return hits[0]


def find_glucose(model):

    return find_exchange(
        model,
        "C6H12O6",
        [
            "EX_glc_D(e)",
            "EX_glc__D_e",
            "EX_glc_D_e",
            "EX_glc(e)",
        ],
        must_contain="glucose",
        must_not_contain=["fructose", "mannose", "galactose", "l-glucose"],
    )


def find_oxygen(model):

    return find_exchange(
        model,
        "O2",
        ["EX_o2(e)", "EX_o2_e", "EX_o2__40__e__41__"],
    )


def find_co2(model):

    return find_exchange(
        model,
        "CO2",
        ["EX_co2(e)", "EX_co2_e", "EX_co2__40__e__41__"],
    )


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


def block_inorganic_carbon_uptake(model, co2_id):
    """Force lower bound to zero on every inorganic-carbon
    exchange, including the CO2 exchange itself.
    """

    for reaction in model.exchanges:

        if reaction.id == co2_id or \
                strip_exchange_id(reaction.id) in INORGANIC_CARBON:

            if reaction.lower_bound < 0.0:
                reaction.lower_bound = 0.0


# ============================================================
# CORE HELPERS
# ============================================================

def _rq_from_solution(solution, oxygen_id, co2_id):

    if solution is None or solution.status != "optimal":
        return None, None, None

    o2 = -float(solution.fluxes[oxygen_id])
    co2 = float(solution.fluxes[co2_id])

    if o2 <= FLUX_ZERO:
        return o2, co2, None

    return o2, co2, co2 / o2


def rq_bounds(model, oxygen, co2):
    """FVA-style RQ_min and RQ_max with pFBA at each extreme."""

    output = {"RQ_min": None, "RQ_max": None}

    saved = co2.bounds
    model.objective = co2

    for sense, tag in (("minimize", "min"), ("maximize", "max")):

        model.objective_direction = sense

        value = model.slim_optimize()

        if value is None or value != value:
            continue

        co2.bounds = (value, value)

        try:
            sol = pfba(model)
        except Exception:
            co2.bounds = saved
            continue

        co2.bounds = saved

        _, _, rq = _rq_from_solution(sol, oxygen.id, co2.id)
        output[f"RQ_{tag}"] = rq

    return output


def co2_producers_at_maximum(model, oxygen, co2, threshold_fraction):
    """Return CO2_max, RQ_at_max, and the list of significant
    CO2-producing reactions at the CO2_max pFBA solution.
    Each entry is (reaction_id, reaction_name, CO2 flux out).
    """

    saved = co2.bounds

    model.objective = co2
    model.objective_direction = "max"

    value = model.slim_optimize()

    if value is None or value != value or value <= FLUX_ZERO:
        return None, None, []

    co2.bounds = (value, value)

    try:
        sol = pfba(model)
    except Exception:
        co2.bounds = saved
        return None, None, []

    co2.bounds = saved

    _, _, rq = _rq_from_solution(sol, oxygen.id, co2.id)

    co2_metabolites = [
        m for m in model.metabolites if (m.formula or "") == "CO2"
    ]

    exchange_ids = set(r.id for r in model.exchanges)

    threshold = threshold_fraction * value

    hits = []

    for reaction in model.reactions:

        if reaction.id in exchange_ids:
            continue

        if "biomass" in reaction.id.lower():
            continue

        flux = sol.fluxes[reaction.id]

        if abs(flux) < FLUX_ZERO:
            continue

        stoich = sum(
            coefficient
            for metabolite, coefficient in reaction.metabolites.items()
            if metabolite in co2_metabolites
        )

        net = stoich * flux

        if net < threshold:
            continue

        hits.append((net, reaction.id, (reaction.name or reaction.id).strip()))

    hits.sort(reverse=True)

    return value, rq, hits


# ============================================================
# SCREEN ONE MODEL
# ============================================================

def screen_model(path, model_name, source):

    try:
        model = cobra.io.read_sbml_model(path)
    except Exception as e:
        return None, f"SBML read failed: {type(e).__name__}"

    glucose = find_glucose(model)
    oxygen = find_oxygen(model)
    co2 = find_co2(model)
    biomass = find_biomass(model)

    if glucose is None:
        return None, "no glucose exchange"
    if oxygen is None:
        return None, "no oxygen exchange"
    if co2 is None:
        return None, "no CO2 exchange"
    if biomass is None:
        return None, "no biomass reaction"

    # --------------------------------------------------------
    # SETUP
    # --------------------------------------------------------

    block_inorganic_carbon_uptake(model, co2.id)

    glucose.bounds = (-FIXED_GLUCOSE_UPTAKE, -FIXED_GLUCOSE_UPTAKE)
    oxygen.lower_bound = -MAX_OXYGEN_UPTAKE

    if oxygen.upper_bound < 0.0:
        oxygen.upper_bound = 0.0

    # Maximise growth first to learn mu_max, then pin biomass
    # at GROWTH_FRACTION * mu_max so downstream CO2 min and max
    # solutions are taken at (near-)maximum growth.
    model.objective = biomass
    model.objective_direction = "max"

    mu_max = model.slim_optimize()

    if mu_max is None or mu_max != mu_max or mu_max <= FLUX_ZERO:
        return None, "no growth achievable"

    biomass.lower_bound = GROWTH_FRACTION * mu_max

    if biomass.upper_bound < biomass.lower_bound:
        biomass.upper_bound = biomass.lower_bound

    # --------------------------------------------------------
    # RQ_min / RQ_max
    # --------------------------------------------------------

    rq = rq_bounds(model, oxygen, co2)

    if rq["RQ_min"] is None or rq["RQ_max"] is None:
        return None, "RQ undefined"

    # --------------------------------------------------------
    # SIGNIFICANT CO2 PRODUCERS AT CO2_max
    # --------------------------------------------------------

    co2_max_value, rq_at_max, producers = co2_producers_at_maximum(
        model, oxygen, co2, SIGNIFICANT_FRACTION,
    )

    if co2_max_value is None or not producers:
        return None, "no significant CO2 producer"

    row = {
        "Model": model_name,
        "Source": source,
        "RQ_min": rq["RQ_min"],
        "RQ_max": rq["RQ_max"],
        "CO2_max": co2_max_value,
        "RQ_at_CO2_max": rq_at_max,
        "N_significant_producers": len(producers),
        "producer_ids": "|".join(rid for _, rid, _ in producers),
        "producer_names": "|".join(name for _, _, name in producers),
        "producer_CO2_fluxes": "|".join(f"{v:.3f}" for v, _, _ in producers),
        "producer_fractions": "|".join(
            f"{v / co2_max_value:.3f}" for v, _, _ in producers
        ),
        "N_reactions_total": len(model.reactions),
        "N_metabolites_total": len(model.metabolites),
    }

    return row, None


# ============================================================
# OUTPUT
# ============================================================

COLUMN_ORDER = [
    "Model",
    "Source",
    "RQ_min",
    "RQ_max",
    "RQ_at_CO2_max",
    "CO2_max",
    "N_significant_producers",
    "producer_ids",
    "producer_names",
    "producer_CO2_fluxes",
    "producer_fractions",
    "N_reactions_total",
    "N_metabolites_total",
]


def save_rows(rows):

    if not rows:
        return

    frame = pd.DataFrame(rows)

    ordered = [c for c in COLUMN_ORDER if c in frame.columns]
    remaining = [c for c in frame.columns if c not in ordered]

    frame = frame[ordered + remaining]

    with pd.ExcelWriter(OUTPUT_PATH, engine="openpyxl") as writer:

        frame.to_excel(writer, sheet_name="per_model", index=False)

        sheet = writer.sheets["per_model"]

        for index, column in enumerate(frame.columns, start=1):

            width = max(len(str(column)) + 2, 14)
            width = min(width, 42)

            sheet.column_dimensions[
                sheet.cell(row=1, column=index).column_letter
            ].width = width

        sheet.freeze_panes = "B2"


def load_previous():

    if not os.path.exists(OUTPUT_PATH):
        return [], set()

    try:
        frame = pd.read_excel(OUTPUT_PATH, sheet_name="per_model")
    except Exception as e:
        print("Could not read existing output, starting fresh:", e)
        return [], set()

    frame = frame.where(pd.notnull(frame), None)

    rows = frame.to_dict("records")

    done = set()

    for row in rows:

        source = str(row.get("Source") or "")
        model = str(row.get("Model") or "")

        if source and model:
            done.add((source, model))

    return rows, done


def format_value(value):

    if value is None:
        return "     n/a"

    try:
        number = float(value)
    except (TypeError, ValueError):
        return "     n/a"

    if number != number:
        return "     n/a"

    if abs(number) >= 1e5:
        return f"{number:8.2e}"

    return f"{number:8.3f}"


def print_row(row, index, total, source):

    print(
        f"[{source}] [{index}/{total}] {row['Model']}\n"
        f"    RQ_min {format_value(row.get('RQ_min'))}"
        f"   RQ_max {format_value(row.get('RQ_max'))}"
        f"   producers: {row.get('N_significant_producers', 0)}\n"
        f"    top: {(row.get('producer_names') or '')[:80]}",
        flush=True,
    )


# ============================================================
# MAIN
# ============================================================

def main():

    for _, zip_name in SOURCES:

        path = os.path.join(SCRIPT_FOLDER, zip_name)

        if not os.path.exists(path):
            print("Missing:", path)
            sys.exit(1)

    print("=" * 66)
    print("CO2 PRODUCER PROFILING for AGORA2 and BiGG")
    print("=" * 66)
    print(f"default medium, glucose {FIXED_GLUCOSE_UPTAKE},"
          f" O2 {MAX_OXYGEN_UPTAKE},"
          f" biomass pinned at {GROWTH_FRACTION} of maximum")
    print(f"significant producer threshold: "
          f"{int(SIGNIFICANT_FRACTION * 100)}% of CO2_max")
    print(f"output {OUTPUT_PATH}")
    print()

    rows, already_done = load_previous()

    if already_done:
        print(f"resuming, {len(already_done)} model-source pairs already"
              f" recorded")
        print()

    temp_dir = tempfile.mkdtemp(prefix="co2_prof_")

    new_this_run = 0

    try:

        for source, zip_name in SOURCES:

            zip_path = os.path.join(SCRIPT_FOLDER, zip_name)

            print()
            print(f"=== SOURCE: {source}  ({zip_name}) ===")
            print()

            index = 0

            with open(zip_path, "rb") as handle:

                for filename, size, chunks in stream_unzip(handle):

                    if isinstance(filename, bytes):
                        filename = filename.decode(
                            "utf-8", errors="replace",
                        )

                    if not filename.lower().endswith(".xml"):

                        for _ in chunks:
                            pass

                        continue

                    index += 1

                    model_name = os.path.basename(filename)

                    if (source, model_name) in already_done:

                        for _ in chunks:
                            pass

                        print(
                            f"[{source}] [{index}] {model_name}\n"
                            f"    already done, skipping",
                            flush=True,
                        )

                        continue

                    temp_path = os.path.join(
                        temp_dir,
                        uuid.uuid4().hex + "_" + model_name,
                    )

                    try:

                        with open(temp_path, "wb") as out:

                            for chunk in chunks:
                                out.write(chunk)

                        row, reason = screen_model(
                            temp_path, model_name, source,
                        )

                        if row is None:

                            print(
                                f"[{source}] [{index}] {model_name}\n"
                                f"    skipped: {reason}",
                                flush=True,
                            )

                        else:

                            rows.append(row)
                            already_done.add((source, model_name))
                            new_this_run += 1

                            print_row(row, index, "?", source)

                            if new_this_run % SAVE_EVERY == 0:
                                save_rows(rows)

                    except Exception as e:

                        print(
                            f"[{source}] [{index}] {model_name}\n"
                            f"    error: {type(e).__name__}: {e}",
                            flush=True,
                        )

                    finally:

                        if os.path.exists(temp_path):

                            try:
                                os.remove(temp_path)
                            except OSError:
                                pass

    finally:

        shutil.rmtree(temp_dir, ignore_errors=True)

    save_rows(rows)

    print()
    print("=" * 66)
    print("DONE")
    print("=" * 66)
    print("total rows written:", len(rows))
    print("saved to:", OUTPUT_PATH)


if __name__ == "__main__":
    main()