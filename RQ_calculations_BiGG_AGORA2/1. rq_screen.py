# ============================================================
# AGORA2 + BiGG SCREEN
# DEFAULT MEDIUM + FORCED GLUCOSE
# RQ + MASS/CHARGE BALANCE DATA EXPORT
#
# INPUT:
#   BiGG.zip
#   AGORA2.zip
#
# ORDER:
#   1. BiGG
#   2. AGORA2
#
# ONLY QUALIFIED MODELS ARE SAVED.
# ============================================================

import os
import sys
import gzip
import uuid
import tempfile
import traceback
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

# ============================================================
# IMPORTS
# ============================================================

import pandas as pd
import cobra
import cobra.io.sbml as cobra_sbml

from stream_unzip import stream_unzip

import memote.support.consistency_helpers as memote_con_helpers
import memote.support.helpers as memote_helpers

# ============================================================
# SETTINGS
# ============================================================

AGORA_ZIP = "AGORA2.zip"
BIGG_ZIP = "BiGG.zip"

OUTPUT_FILE = "GEM_screening_data.xlsx"

# Force glucose uptake to:
# 1 mmol / gDW / h
FIXED_GLUCOSE_UPTAKE = 1.0

# Maximum oxygen uptake:
# 20 mmol / gDW / h
MAX_OXYGEN_UPTAKE = 20.0

# Growth retained for RQ range calculations
GROWTH_FRACTION = 0.999

RQ_TOLERANCE = 1e-6

SAVE_EVERY = 10

MAX_VALIDATION_ERRORS_SHOWN = 5

SCRIPT_FOLDER = os.path.dirname(
    os.path.abspath(__file__)
)

AGORA_PATH = os.path.join(
    SCRIPT_FOLDER,
    AGORA_ZIP
)

BIGG_PATH = os.path.join(
    SCRIPT_FOLDER,
    BIGG_ZIP
)

OUTPUT_PATH = os.path.join(
    SCRIPT_FOLDER,
    OUTPUT_FILE
)

# ============================================================
# EXCEL COLUMNS
# ============================================================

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
# ROBUST SBML LOADING
# ============================================================

def read_sbml_robust(path, model_name):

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

            if (
                cleaned_path
                and os.path.exists(cleaned_path)
            ):
                try:
                    os.remove(cleaned_path)
                except Exception:
                    pass

        reason = (
            f"{type(first_error).__name__}: "
            f"{first_error}"
        )

        try:

            _, sbml_errors = (
                cobra_sbml.validate_sbml_model(
                    path,
                    check_model=False,
                )
            )

            if sbml_errors:

                messages = []

                for category, errors in sbml_errors.items():

                    if not errors:
                        continue

                    shown = errors[
                        :MAX_VALIDATION_ERRORS_SHOWN
                    ]

                    messages.append(
                        f"{category}: "
                        + " | ".join(
                            str(x) for x in shown
                        )
                    )

                if messages:
                    reason = "; ".join(messages)

        except Exception:
            pass

        return None, reason


# ============================================================
# BIOMASS DETECTION
# ============================================================

def find_biomass_reaction(model):

    try:
        candidates = (
            memote_helpers.find_biomass_reaction(model)
        )
    except Exception:
        candidates = []

    buzzwords = (
        "bio1"
        "biomass",
        "growth",
    )

    def has_buzzword(r):

        text = (
            r.id.lower()
            + " "
            + (r.name or "").lower()
        )

        return any(
            x in text
            for x in buzzwords
        )

    preferred = [
        r for r in candidates
        if has_buzzword(r)
    ]

    if preferred:
        return preferred[0]

    direct_hits = [
        r
        for r in model.reactions
        if has_buzzword(r)
    ]

    if direct_hits:

        direct_hits.sort(
            key=lambda r: -len(r.metabolites)
        )

        return direct_hits[0]

    return (
        candidates[0]
        if candidates
        else None
    )


# ============================================================
# EXCHANGE DETECTION
# ============================================================

def find_exchange_by_metabolite(
    model,
    formula,
    name_must_contain=None,
    name_must_not_contain=None,
    fast_path_ids=None,
):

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

        met = next(
            iter(rxn.metabolites)
        )

        if (
            (met.formula or "").strip()
            != formula
        ):
            continue

        name = (
            met.name or ""
        ).lower()

        if (
            name_must_contain
            and name_must_contain
            not in name
        ):
            continue

        if (
            name_must_not_contain
            and any(
                x in name
                for x in name_must_not_contain
            )
        ):
            continue

        candidates.append(rxn)

    if not candidates:
        return None

    candidates.sort(
        key=lambda r: len(r.id)
    )

    return candidates[0]


# ============================================================
# GLUCOSE
# ============================================================

def find_glucose_exchange(model):

    return find_exchange_by_metabolite(

        model,

        formula="C6H12O6",

        name_must_contain="glucose",

        name_must_not_contain=[
            "fructose",
            "mannose",
            "galactose",
            "l-glucose",
        ],

        fast_path_ids=[
            "EX_glc__D_e",
            "EX_glc_D_e",
            "EX_glc_D__40__e__41__",
            "EX_glc(e)",
            "EX_glc_D(e)",
        ],
    )


# ============================================================
# OXYGEN
# ============================================================

def find_oxygen_exchange(model):

    return find_exchange_by_metabolite(

        model,

        formula="O2",

        fast_path_ids=[
            "EX_o2_e",
            "EX_o2__40__e__41__",
            "EX_o2(e)",
        ],
    )


# ============================================================
# CO2
# ============================================================

def find_co2_exchange(model):

    return find_exchange_by_metabolite(

        model,

        formula="CO2",

        fast_path_ids=[
            "EX_co2_e",
            "EX_co2__40__e__41__",
            "EX_co2(e)",
        ],
    )


# ============================================================
# DEFAULT MEDIUM
#
# IMPORTANT:
#
# We DO NOT construct a synthetic medium.
# We DO NOT close other carbon sources.
# We DO NOT hard-code inorganic nutrients.
#
# The model's existing/default medium is retained.
# ============================================================

def preserve_default_medium(model):
    return model.medium


# ============================================================
# MASS / CHARGE BALANCE
# ============================================================

def count_mass_charge_balance(model):

    try:

        internal_rxns = (
            memote_con_helpers
            .get_internals(model)
        )

    except Exception:

        return 0, 0, 0, 0

    n_checked = len(internal_rxns)

    n_mass = 0
    n_charge = 0
    n_both = 0

    for r in internal_rxns:

        try:

            mass_ok = (
                memote_con_helpers
                .is_mass_balanced(r)
            )

        except Exception:

            mass_ok = False

        try:

            charge_ok = (
                memote_con_helpers
                .is_charge_balanced(r)
            )

        except Exception:

            charge_ok = False

        if mass_ok:
            n_mass += 1

        if charge_ok:
            n_charge += 1

        if mass_ok and charge_ok:
            n_both += 1

    return (
        n_checked,
        n_mass,
        n_charge,
        n_both,
    )


# ============================================================
# SCREEN ONE MODEL
# ============================================================

def screen_model(
    sbml_path,
    model_name,
    source,
):

    result = {
        c: None
        for c in COLUMNS
    }

    result["Model"] = model_name
    result["Source"] = source

    try:

        # ----------------------------------------------------
        # READ MODEL
        # ----------------------------------------------------

        model, read_error = (
            read_sbml_robust(
                sbml_path,
                model_name,
            )
        )

        if model is None:

            return (
                None,
                f"SBML read failed: {read_error}",
            )

        # ----------------------------------------------------
        # MODEL COUNTS
        # ----------------------------------------------------

        result["N_reactions_total"] = (
            len(model.reactions)
        )

        result["N_metabolites_total"] = (
            len(model.metabolites)
        )

        result["N_genes_total"] = (
            len(model.genes)
        )

        # ----------------------------------------------------
        # MASS / CHARGE
        # ----------------------------------------------------

        (
            n_checked,
            n_mass,
            n_charge,
            n_both,
        ) = count_mass_charge_balance(model)

        result["N_reactions_checked"] = (
            n_checked
        )

        result["N_mass_balanced"] = (
            n_mass
        )

        result["N_charge_balanced"] = (
            n_charge
        )

        result["N_both_balanced"] = (
            n_both
        )

        # ----------------------------------------------------
        # BIOMASS
        # ----------------------------------------------------

        biomass = find_biomass_reaction(model)

        if biomass is None:

            return (
                None,
                "no biomass reaction found",
            )

        # ----------------------------------------------------
        # EXCHANGES
        # ----------------------------------------------------

        glucose_rxn = (
            find_glucose_exchange(model)
        )

        if glucose_rxn is None:

            return (
                None,
                "no glucose exchange reaction found",
            )

        oxygen_rxn = (
            find_oxygen_exchange(model)
        )

        if oxygen_rxn is None:

            return (
                None,
                "no oxygen exchange reaction found",
            )

        co2_rxn = (
            find_co2_exchange(model)
        )

        if co2_rxn is None:

            return (
                None,
                "no CO2 exchange reaction found",
            )

        result["Glucose_exchange_id"] = (
            glucose_rxn.id
        )

        result["Oxygen_exchange_id"] = (
            oxygen_rxn.id
        )

        result["CO2_exchange_id"] = (
            co2_rxn.id
        )

        # ----------------------------------------------------
        # KEEP MODEL DEFAULT MEDIUM
        # ----------------------------------------------------

        preserve_default_medium(model)

        # ----------------------------------------------------
        # FORCE GLUCOSE = 1
        # ----------------------------------------------------

        glucose_rxn.bounds = (
            -FIXED_GLUCOSE_UPTAKE,
            -FIXED_GLUCOSE_UPTAKE,
        )

        # ----------------------------------------------------
        # OXYGEN AVAILABLE UP TO 20
        # ----------------------------------------------------

        oxygen_rxn.lower_bound = (
            -MAX_OXYGEN_UPTAKE
        )

        # Keep the existing upper bound unless
        # it is below zero.

        if oxygen_rxn.upper_bound < 0:

            oxygen_rxn.upper_bound = 0.0

        # ----------------------------------------------------
        # MAXIMIZE GROWTH
        # ----------------------------------------------------

        model.objective = biomass
        model.objective_direction = "max"

        sol1 = model.optimize()

        if sol1.status != "optimal":

            return (
                None,
                "growth optimization not optimal "
                f"(status={sol1.status})",
            )

        if sol1.objective_value is None:

            return (
                None,
                "growth optimization returned "
                "no objective value",
            )

        mu_max = float(
            sol1.objective_value
        )

        if mu_max <= 1e-9:

            return (
                None,
                f"growth rate too low ({mu_max})",
            )

        result["Growth_rate"] = mu_max

        result["Glucose_consumption"] = (
            FIXED_GLUCOSE_UPTAKE
        )

        # ----------------------------------------------------
        # DEFAULT RQ
        # ----------------------------------------------------

        o2_default = max(
            0.0,
            -float(
                sol1.fluxes[
                    oxygen_rxn.id
                ]
            ),
        )

        co2_default = max(
            0.0,
            float(
                sol1.fluxes[
                    co2_rxn.id
                ]
            ),
        )

        result[
            "Oxygen_consumption_default"
        ] = o2_default

        result[
            "CO2_production_default"
        ] = co2_default

        if o2_default > 1e-9:

            result["RQ_default"] = (
                co2_default
                / o2_default
            )

        # ----------------------------------------------------
        # FIX GROWTH AT 99.9% OF MAXIMUM
        # ----------------------------------------------------

        biomass.lower_bound = (
            GROWTH_FRACTION * mu_max
        )

        if (
            biomass.upper_bound
            < biomass.lower_bound
        ):

            biomass.upper_bound = (
                biomass.lower_bound
            )

        # ----------------------------------------------------
        # MINIMUM CO2
        # ----------------------------------------------------

        model.objective = co2_rxn
        model.objective_direction = "min"

        sol_min = model.optimize()

        if sol_min.status != "optimal":

            return (
                None,
                "CO2 min optimization not optimal "
                f"(status={sol_min.status})",
            )

        # ----------------------------------------------------
        # MAXIMUM CO2
        # ----------------------------------------------------

        model.objective_direction = "max"

        sol_max = model.optimize()

        if sol_max.status != "optimal":

            return (
                None,
                "CO2 max optimization not optimal "
                f"(status={sol_max.status})",
            )

        # ----------------------------------------------------
        # CO2 MIN
        # ----------------------------------------------------

        o2_min = max(
            0.0,
            -float(
                sol_min.fluxes[
                    oxygen_rxn.id
                ]
            ),
        )

        co2_min = max(
            0.0,
            float(
                sol_min.fluxes[
                    co2_rxn.id
                ]
            ),
        )

        result["O2_at_CO2min"] = o2_min
        result["CO2_at_CO2min"] = co2_min

        rq_at_min = (
            co2_min / o2_min
            if o2_min > 1e-9
            else None
        )

        result["RQ_at_CO2min"] = rq_at_min

        # ----------------------------------------------------
        # CO2 MAX
        # ----------------------------------------------------

        o2_max = max(
            0.0,
            -float(
                sol_max.fluxes[
                    oxygen_rxn.id
                ]
            ),
        )

        co2_max = max(
            0.0,
            float(
                sol_max.fluxes[
                    co2_rxn.id
                ]
            ),
        )

        result["O2_at_CO2max"] = o2_max
        result["CO2_at_CO2max"] = co2_max

        rq_at_max = (
            co2_max / o2_max
            if o2_max > 1e-9
            else None
        )

        result["RQ_at_CO2max"] = rq_at_max

        # ----------------------------------------------------
        # RQ RANGE
        # ----------------------------------------------------

        candidates = [
            x
            for x in (
                rq_at_min,
                rq_at_max,
            )
            if x is not None
        ]

        if not candidates:

            return (
                None,
                "no valid O2 flux at either "
                "CO2 min or CO2 max",
            )

        rq_min = min(candidates)
        rq_max = max(candidates)

        result["RQ_min"] = rq_min
        result["RQ_max"] = rq_max

        result["RQ_range"] = (
            rq_max - rq_min
        )

        if rq_min > (
            1.0 + RQ_TOLERANCE
        ):

            result[
                "RQ_category"
            ] = "always_above_1"

        elif rq_max < (
            1.0 - RQ_TOLERANCE
        ):

            result[
                "RQ_category"
            ] = "always_below_1"

        else:

            result[
                "RQ_category"
            ] = "spans_1"

        return result, None

    except Exception as e:

        return (
            None,
            f"{type(e).__name__}: {e}",
        )


# ============================================================
# PRINT RESULT
# ============================================================

def print_result(
    result,
    current,
    total,
    source,
):

    growth = result["Growth_rate"]

    rq = result["RQ_default"]

    rmin = result["RQ_min"]

    rmax = result["RQ_max"]

    category = result["RQ_category"]

    rq_s = (
        f"{rq:.3f}"
        if rq is not None
        else "n/a"
    )

    rmin_s = (
        f"{rmin:.3f}"
        if rmin is not None
        else "n/a"
    )

    rmax_s = (
        f"{rmax:.3f}"
        if rmax is not None
        else "n/a"
    )

    print(
        f"[{source} {current}/{total}] "
        f"{result['Model']} | "
        f"Growth={growth:.6f} | "
        f"RQ_default={rq_s} | "
        f"RQ=[{rmin_s}, {rmax_s}] | "
        f"{category}",
        flush=True,
    )


# ============================================================
# SAVE
# ============================================================

def save_results(results):

    df = pd.DataFrame(
        results,
        columns=COLUMNS,
    )

    df.to_excel(
        OUTPUT_PATH,
        index=False,
    )

    return df


# ============================================================
# BIGG
# ============================================================

def process_bigg(
    results,
    save_counter,
):

    print()
    print("=" * 70)
    print("PROCESSING BiGG")
    print("=" * 70)

    if not os.path.exists(BIGG_PATH):

        raise FileNotFoundError(
            f"Could not find:\n{BIGG_PATH}"
        )

    temp_dir = tempfile.mkdtemp(
        prefix="bigg_screen_"
    )

    try:

        with zipfile.ZipFile(
            BIGG_PATH,
            "r",
        ) as z:

            model_files = [
                x
                for x in z.namelist()
                if x.lower().endswith(
                    (".xml", ".sbml")
                )
            ]

            total = len(model_files)

            print(
                f"BiGG models found: {total}"
            )

            for current, filename in enumerate(
                model_files,
                start=1,
            ):

                model_name = (
                    "BiGG:"
                    + os.path.basename(filename)
                )

                temp_path = os.path.join(
                    temp_dir,
                    f"{uuid.uuid4().hex}_"
                    + os.path.basename(filename),
                )

                try:

                    with z.open(filename) as src:

                        with open(
                            temp_path,
                            "wb",
                        ) as dst:

                            shutil.copyfileobj(
                                src,
                                dst,
                            )

                    result, reason = screen_model(
                        temp_path,
                        model_name,
                        "BiGG",
                    )

                    if result is not None:

                        results.append(result)

                        print_result(
                            result,
                            current,
                            total,
                            "BiGG",
                        )

                        save_counter[0] += 1

                        if (
                            save_counter[0]
                            % SAVE_EVERY
                            == 0
                        ):

                            save_results(
                                results
                            )

                            print(
                                f">>> Excel updated "
                                f"({len(results)} "
                                f"qualified models)",
                                flush=True,
                            )

                    else:

                        print(
                            f"[BiGG "
                            f"{current}/{total}] "
                            f"{model_name} | "
                            f"NOT QUALIFIED "
                            f"(reason: {reason})",
                            flush=True,
                        )

                except Exception as e:

                    print(
                        f"[BiGG "
                        f"{current}/{total}] "
                        f"FAILED: {model_name}"
                    )

                    print(
                        f"    Reason: {e}"
                    )

                finally:

                    try:

                        if os.path.exists(
                            temp_path
                        ):
                            os.remove(
                                temp_path
                            )

                    except Exception:
                        pass

    finally:

        shutil.rmtree(
            temp_dir,
            ignore_errors=True,
        )


# ============================================================
# AGORA2
# ============================================================

def process_agora(
    results,
    save_counter,
):

    print()
    print("=" * 70)
    print("PROCESSING AGORA2")
    print("=" * 70)

    if not os.path.exists(AGORA_PATH):

        raise FileNotFoundError(
            f"Could not find:\n{AGORA_PATH}"
        )

    temp_dir = tempfile.mkdtemp(
        prefix="agora2_screen_"
    )

    current = 0

    try:

        with open(
            AGORA_PATH,
            "rb",
        ) as zip_file:

            for (
                filename,
                file_size,
                file_chunks,
            ) in stream_unzip(zip_file):

                if isinstance(
                    filename,
                    bytes,
                ):

                    filename = filename.decode(
                        "utf-8",
                        errors="replace",
                    )

                filename_lower = (
                    filename.lower()
                )

                if (
                    filename_lower.endswith("/")
                    or not filename_lower.endswith(
                        ".xml"
                    )
                ):

                    for chunk in file_chunks:
                        pass

                    continue

                current += 1

                total_display = 7302

                model_name = (
                    "AGORA2:"
                    + os.path.basename(filename)
                )

                temp_path = os.path.join(
                    temp_dir,
                    f"{uuid.uuid4().hex}_"
                    + os.path.basename(filename),
                )

                try:

                    with open(
                        temp_path,
                        "wb",
                    ) as output_file:

                        for chunk in file_chunks:

                            output_file.write(
                                chunk
                            )

                    result, reason = screen_model(
                        temp_path,
                        model_name,
                        "AGORA2",
                    )

                    if result is not None:

                        results.append(result)

                        print_result(
                            result,
                            current,
                            total_display,
                            "AGORA2",
                        )

                        save_counter[0] += 1

                        if (
                            save_counter[0]
                            % SAVE_EVERY
                            == 0
                        ):

                            save_results(
                                results
                            )

                            print(
                                f">>> Excel updated "
                                f"({len(results)} "
                                f"qualified models)",
                                flush=True,
                            )

                    else:

                        print(
                            f"[AGORA2 "
                            f"{current}/{total_display}] "
                            f"{model_name} | "
                            f"NOT QUALIFIED "
                            f"(reason: {reason})",
                            flush=True,
                        )

                except Exception as e:

                    print(
                        f"ERROR processing: "
                        f"{filename}"
                    )

                    print(
                        f"Reason: {e}"
                    )

                finally:

                    try:

                        if os.path.exists(
                            temp_path
                        ):
                            os.remove(
                                temp_path
                            )

                    except Exception:
                        pass

    finally:

        shutil.rmtree(
            temp_dir,
            ignore_errors=True,
        )


# ============================================================
# MAIN
# ============================================================

def main():

    print()
    print("=" * 70)
    print("BiGG + AGORA2 RQ SCREEN")
    print("=" * 70)

    print(
        f"BiGG ZIP:  {BIGG_PATH}"
    )

    print(
        f"AGORA2 ZIP: {AGORA_PATH}"
    )

    print(
        f"Output: {OUTPUT_PATH}"
    )

    print()

    print(
        "Medium: DEFAULT MODEL MEDIUM"
    )

    print(
        f"Forced glucose uptake: "
        f"{FIXED_GLUCOSE_UPTAKE}"
    )

    print(
        f"Maximum O2 uptake: "
        f"{MAX_OXYGEN_UPTAKE}"
    )

    print(
        f"Growth fraction: "
        f"{GROWTH_FRACTION}"
    )

    results = []

    save_counter = [0]

    # ========================================================
    # BIGG FIRST
    # ========================================================

    try:

        process_bigg(
            results,
            save_counter,
        )

    except Exception as e:

        print()
        print(
            f"BiGG PROCESSING FAILED: {e}"
        )

        traceback.print_exc()

    # ========================================================
    # AGORA2 SECOND
    # ========================================================

    try:

        process_agora(
            results,
            save_counter,
        )

    except Exception as e:

        print()
        print(
            f"AGORA2 PROCESSING FAILED: {e}"
        )

        traceback.print_exc()

    # ========================================================
    # FINAL SAVE
    # ========================================================

    df = save_results(
        results
    )

    print()
    print("=" * 70)
    print("SCREENING COMPLETE")
    print("=" * 70)

    print(
        f"Qualified models saved: "
        f"{len(df)}"
    )

    if len(df) > 0:

        print()
        print(
            "RQ categories:"
        )

        print(
            df[
                "RQ_category"
            ].value_counts()
        )

        print()
        print(
            "Models by source:"
        )

        print(
            df[
                "Source"
            ].value_counts()
        )

    print()
    print(
        "Excel saved to:"
    )

    print(
        OUTPUT_PATH
    )

    print()
    print("DONE.")


if __name__ == "__main__":
    main()