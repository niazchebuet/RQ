# ============================================================
# RQ SCREENING MANUSCRIPT  -- all figures, one script
#   Figure1.png  (7 panels A-G)
#   Figure2.png  (5 panels A-E)
# INPUTS : GEM_screening_data.xlsx, CO2_producer_profile_clean.xlsx,
#          coupling_test_all.xlsx, oxygen_coupling.xlsx
# OUTPUTS: Figure1.png, Figure2.png,
#          figure_statistics.xlsx, Figure2_stats.xlsx   (PNG only)
# ============================================================

import os
import numpy as np
import pandas as pd
import openpyxl
from scipy import stats
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
from matplotlib.colors import LinearSegmentedColormap

SCRIPT_FOLDER = os.path.dirname(os.path.abspath(__file__))
SCREEN_PATH = os.path.join(SCRIPT_FOLDER, "GEM_screening_data.xlsx")
PROFILE_PATH = os.path.join(SCRIPT_FOLDER, "CO2_producer_profile_clean.xlsx")
COUPLING_PATH = os.path.join(SCRIPT_FOLDER, "coupling_test_all.xlsx")
OXYGEN_PATH = os.path.join(SCRIPT_FOLDER, "oxygen_coupling.xlsx")

FIG_WIDTH_DOUBLE = 7.08
DPI_RASTER = 600
COLOR_BIGG = "#176B6B"
COLOR_AGORA = "#8E5572"
COLOR_NEUTRAL = "#8A8A8A"
TEAL = "#2E7D7B"
MAUVE = "#8C5A70"

BASE_RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.7, "xtick.major.width": 0.7,
    "ytick.major.width": 0.7, "mathtext.fontset": "dejavusans",
}

STATS_LOG = []


# ============================================================
# SHARED HELPERS  (Figure 1)
# ============================================================
def load_sheet(path):
    wb = openpyxl.load_workbook(path, data_only=True)
    ws = wb.worksheets[0]
    headers = [c.value for c in ws[1]]
    idx = {h: i for i, h in enumerate(headers)}
    rows = list(ws.iter_rows(min_row=2, values_only=True))
    return rows, idx


def panel_label(ax, letter):
    ax.text(-0.16, 1.08, letter, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="top", ha="left")


def scatter_open(ax, x, y, color, size=24, alpha=0.35, lw=0.7, **kw):
    return ax.scatter(x, y, s=size, facecolors="none", edgecolors=color,
                      marker="o", linewidths=lw, alpha=alpha, **kw)


def sig_stars(p):
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "n.s."


def log_stat(figure, panel, comparison, test, statistic, p_value,
             n1=None, n2=None):
    STATS_LOG.append({"Figure": figure, "Panel": panel,
                      "Comparison": comparison, "Test": test,
                      "Statistic": statistic, "p_value": p_value,
                      "n1": n1, "n2": n2})


def save_stats_workbook():
    path = os.path.join(SCRIPT_FOLDER, "figure_statistics.xlsx")
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Figure_statistics"
    ws.append(["Figure", "Panel", "Comparison", "Test", "Statistic",
               "p_value", "n1", "n2"])
    for r in STATS_LOG:
        ws.append([r["Figure"], r["Panel"], r["Comparison"], r["Test"],
                   r["Statistic"], r["p_value"], r["n1"], r["n2"]])
    wb.save(path)
    print("Statistics saved to:", path)


def source_legend():
    return [
        Line2D([0], [0], marker="o", color=COLOR_BIGG, linestyle="none",
               markerfacecolor="none", markeredgewidth=1.1, markersize=6,
               label="BiGG"),
        Line2D([0], [0], marker="o", color=COLOR_AGORA, linestyle="none",
               markerfacecolor="none", markeredgewidth=1.1, markersize=6,
               label="AGORA2"),
    ]


def correlation_panel(ax, dataset, source_name, color, idx,
                      balance_key, balance_label):
    x = np.array([r[idx[balance_key]] / r[idx["N_reactions_checked"]]
                  for r in dataset])
    rq_min = np.array([r[idx["RQ_min"]] for r in dataset])
    rq_max = np.array([r[idx["RQ_max"]] for r in dataset])
    rho_min, p_min = stats.spearmanr(x, rq_min)
    rho_max, p_max = stats.spearmanr(x, rq_max)
    log_stat("Figure 1", ax.get_label(),
             f"{source_name}, {balance_key} vs RQ minimum",
             "Spearman correlation", rho_min, p_min, len(x), None)
    log_stat("Figure 1", ax.get_label(),
             f"{source_name}, {balance_key} vs RQ maximum",
             "Spearman correlation", rho_max, p_max, len(x), None)
    scatter_open(ax, x, rq_min, color, size=20, alpha=0.35, lw=0.7,
                 rasterized=True)
    ax.scatter(x, rq_max, s=16, marker="+", color=color, linewidths=0.7,
               alpha=0.35, rasterized=True)
    ax.axhline(y=1.0, color=COLOR_NEUTRAL, linewidth=0.8, linestyle="--",
               zorder=0)
    ax.set_yscale("log")
    ax.set_xlabel(balance_label)
    ax.set_ylabel("RQ")
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.tick_params(axis="x", labelrotation=0)
    ax.set_title(source_name, fontsize=8, pad=3)


# ============================================================
# FIGURE 1  (7 panels A-G)  -- COMPACT
# ============================================================
def make_figure1():
    plt.rcParams.update(BASE_RC)
    rows, idx = load_sheet(SCREEN_PATH)

    bigg = [r for r in rows if r[idx["Source"]] == "BiGG"
            and r[idx["RQ_min"]] is not None and r[idx["RQ_max"]] is not None]
    agora = [r for r in rows if r[idx["Source"]] == "AGORA2"
             and r[idx["RQ_min"]] is not None and r[idx["RQ_max"]] is not None]
    valid_rows = [r for r in rows if (
        r[idx["RQ_min"]] is not None and r[idx["RQ_max"]] is not None
        and r[idx["N_reactions_checked"]] is not None
        and r[idx["N_reactions_checked"]] > 0
        and r[idx["N_mass_balanced"]] is not None
        and r[idx["N_charge_balanced"]] is not None)]
    bigg_v = [r for r in valid_rows if r[idx["Source"]] == "BiGG"]
    agora_v = [r for r in valid_rows if r[idx["Source"]] == "AGORA2"]

    fig = plt.figure(figsize=(FIG_WIDTH_DOUBLE, 6.9))
    gs = fig.add_gridspec(3, 6, height_ratios=[2.6, 2.0, 2.0],
                          hspace=0.48, wspace=1.05)
    axA = fig.add_subplot(gs[0, 0:2])
    axB = fig.add_subplot(gs[0, 2:4])
    axC = fig.add_subplot(gs[0, 4:6])
    axD = fig.add_subplot(gs[1, 0:3])
    axE = fig.add_subplot(gs[1, 3:6])
    axF = fig.add_subplot(gs[2, 0:3])
    axG = fig.add_subplot(gs[2, 3:6])

    # Panel A
    ax = axA
    for dataset, color in [(agora, COLOR_AGORA), (bigg, COLOR_BIGG)]:
        o2_pts, co2_pts = [], []
        for r in dataset:
            for o2_key, co2_key in [("O2_at_CO2min", "CO2_at_CO2min"),
                                    ("O2_at_CO2max", "CO2_at_CO2max")]:
                o2v = r[idx[o2_key]]
                co2v = r[idx[co2_key]]
                if o2v is not None and co2v is not None and o2v > 0 and co2v > 0:
                    o2_pts.append(o2v)
                    co2_pts.append(co2v)
        scatter_open(ax, np.array(o2_pts), np.array(co2_pts), color,
                     size=26, alpha=0.30, rasterized=True)
    xline = np.array([0.01, 1000])
    ax.plot(xline, xline, color=COLOR_NEUTRAL, linewidth=0.9,
            linestyle="--", zorder=1)
    ax.axvline(x=20, color=COLOR_NEUTRAL, linewidth=0.7, linestyle=":", zorder=1)
    ax.axhline(y=1000, color=COLOR_NEUTRAL, linewidth=0.7, linestyle=":", zorder=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.01, 2000)
    ax.set_ylim(0.01, 2000)
    ax.set_xlabel("O$_2$ uptake (mmol gDW$^{-1}$ h$^{-1}$)")
    ax.set_ylabel("CO$_2$ production (mmol gDW$^{-1}$ h$^{-1}$)")
    ax.legend(handles=source_legend(), loc="lower right", frameon=False,
              fontsize=7)
    panel_label(ax, "A")

    # Panel B
    ax = axB
    bigg_min = np.array([r[idx["RQ_min"]] for r in bigg])
    bigg_max = np.array([r[idx["RQ_max"]] for r in bigg])
    agora_min = np.array([r[idx["RQ_min"]] for r in agora])
    agora_max = np.array([r[idx["RQ_max"]] for r in agora])
    _, p_min = stats.mannwhitneyu(bigg_min, agora_min, alternative="two-sided")
    _, p_max = stats.mannwhitneyu(bigg_max, agora_max, alternative="two-sided")
    log_stat("Figure 1", "B", "BiGG vs AGORA2, RQ minimum", "Mann-Whitney U",
             None, p_min, len(bigg_min), len(agora_min))
    log_stat("Figure 1", "B", "BiGG vs AGORA2, RQ maximum", "Mann-Whitney U",
             None, p_max, len(bigg_max), len(agora_max))
    positions = [1, 2, 3.5, 4.5]
    box_data = [bigg_min, bigg_max, agora_min, agora_max]
    box_colors = [COLOR_BIGG, COLOR_BIGG, COLOR_AGORA, COLOR_AGORA]
    box_hatches = ["", "///", "", "///"]
    bp = ax.boxplot(box_data, positions=positions, widths=0.7,
                    showfliers=False, patch_artist=True, zorder=2)
    for patch, color, hatch in zip(bp["boxes"], box_colors, box_hatches):
        patch.set_facecolor(color)
        patch.set_alpha(0.25)
        patch.set_edgecolor("black")
        patch.set_linewidth(0.9)
        patch.set_hatch(hatch)
    for element in ["whiskers", "caps", "medians"]:
        for line in bp[element]:
            line.set_color("black")
            line.set_linewidth(0.7)
    rng = np.random.default_rng(42)
    for pos, vals, color in zip(positions, box_data, box_colors):
        plot_vals = vals
        if len(vals) > 400:
            plot_vals = rng.choice(vals, size=400, replace=False)
        jitter = rng.normal(0, 0.08, size=len(plot_vals))
        scatter_open(ax, np.full(len(plot_vals), pos) + jitter, plot_vals,
                     color, size=16, alpha=0.30, zorder=1, rasterized=True)
    ax.axhline(y=1.0, color=COLOR_NEUTRAL, linewidth=0.9, linestyle="--", zorder=1)
    ax.set_yscale("log")
    ax.set_xticks(positions)
    ax.set_xticklabels(["min", "max", "min", "max"])
    ax.set_ylabel("Respiratory quotient (RQ)")
    ax.text(1.5, -0.18, "BiGG", transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=7, fontweight="bold")
    ax.text(4.0, -0.18, "AGORA2", transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=7, fontweight="bold")
    y_min_bracket = max(bigg_min.max(), agora_min.max()) * 1.4
    ax.plot([1, 1, 3.5, 3.5],
            [y_min_bracket, y_min_bracket * 1.15, y_min_bracket * 1.15,
             y_min_bracket], color="black", linewidth=0.7)
    ax.text(2.25, y_min_bracket * 1.2, sig_stars(p_min), ha="center",
            va="bottom", fontsize=7)
    y_max_bracket = max(bigg_max.max(), agora_max.max()) * 4
    ax.plot([2, 2, 4.5, 4.5],
            [y_max_bracket, y_max_bracket * 1.15, y_max_bracket * 1.15,
             y_max_bracket], color="black", linewidth=0.7)
    ax.text(3.25, y_max_bracket * 1.2, sig_stars(p_max), ha="center",
            va="bottom", fontsize=7)
    ax.set_ylim(top=y_max_bracket * 3)
    panel_label(ax, "B")

    # Panel C
    ax = axC
    counts, totals = {}, {}
    for src in ["BiGG", "AGORA2"]:
        sub = [r for r in rows if r[idx["Source"]] == src
               and r[idx["RQ_min"]] is not None and r[idx["RQ_max"]] is not None]
        totals[src] = len(sub)
        counts[src] = sum(1 for r in sub if (r[idx["CO2_at_CO2max"]] is not None
                          and r[idx["CO2_at_CO2max"]] >= 999))
    table = [[counts["BiGG"], totals["BiGG"] - counts["BiGG"]],
             [counts["AGORA2"], totals["AGORA2"] - counts["AGORA2"]]]
    odds, p_fisher = stats.fisher_exact(table)
    log_stat("Figure 1", "C", "BiGG vs AGORA2, models reaching CO2 ceiling",
             "Fisher's exact", odds, p_fisher, totals["BiGG"], totals["AGORA2"])
    pct = {src: 100 * counts[src] / totals[src] for src in ["BiGG", "AGORA2"]}
    ax.bar(["BiGG", "AGORA2"], [pct["BiGG"], pct["AGORA2"]],
           color=[COLOR_BIGG, COLOR_AGORA], alpha=0.6, edgecolor="black",
           linewidth=1.2, width=0.5)
    for i, src in enumerate(["BiGG", "AGORA2"]):
        ax.text(i, pct[src] + 3, f"{pct[src]:.0f}%", ha="center", va="bottom",
                fontsize=7, fontweight="bold")
        ax.text(i, pct[src] / 2, f"{counts[src]}/{totals[src]}", ha="center",
                va="center", fontsize=5.5, color="white")
    y_bracket = max(pct.values()) + 15
    ax.plot([0, 0, 1, 1], [y_bracket, y_bracket + 3, y_bracket + 3, y_bracket],
            color="black", linewidth=0.8)
    ax.text(0.5, y_bracket + 4, sig_stars(p_fisher), ha="center", va="bottom",
            fontsize=9)
    ax.set_ylim(0, y_bracket + 16)
    ax.set_ylabel("Models able to reach the CO$_2$ ceiling (%)")
    panel_label(ax, "C")

    # Panels D-G
    axD.set_label("D")
    correlation_panel(axD, bigg_v, "BiGG", COLOR_BIGG, idx,
                      "N_mass_balanced", "Mass-balanced reaction fraction")
    panel_label(axD, "D")
    axE.set_label("E")
    correlation_panel(axE, bigg_v, "BiGG", COLOR_BIGG, idx,
                      "N_charge_balanced", "Charge-balanced reaction fraction")
    panel_label(axE, "E")
    axF.set_label("F")
    correlation_panel(axF, agora_v, "AGORA2", COLOR_AGORA, idx,
                      "N_mass_balanced", "Mass-balanced reaction fraction")
    panel_label(axF, "F")
    axG.set_label("G")
    correlation_panel(axG, agora_v, "AGORA2", COLOR_AGORA, idx,
                      "N_charge_balanced", "Charge-balanced reaction fraction")
    panel_label(axG, "G")
    rq_handles = [
        Line2D([0], [0], marker="o", color="black", linestyle="none",
               markerfacecolor="none", markeredgewidth=0.9, markersize=6,
               label="RQ minimum"),
        Line2D([0], [0], marker="+", color="black", linestyle="none",
               markersize=7, label="RQ maximum"),
    ]
    axD.legend(handles=rq_handles, loc="upper right", frameon=False,
               fontsize=7, handletextpad=0.4, borderaxespad=0.3)

    fig.savefig(os.path.join(SCRIPT_FOLDER, "Figure1.png"),
                dpi=DPI_RASTER, bbox_inches="tight")
    plt.close(fig)
    print("Figure1.png saved at 600 DPI.")


# ============================================================
# FIGURE 2  (A-E)  -- 4-column layout, D label and colorbar fixed
# ============================================================
AGORA_EXACT = ["CBMKr", "PPCr", "IOR3"]
AGORA_PREFIX = {"3OAS family": "3OAS"}
BIGG_STEMS = {"PDH": ("PDH",), "ICDHyr": ("ICDHyr", "ICDHy", "ICDH"),
              "AKGDH": ("AKGDH", "AKGDm", "AKGD")}


def split_ids(cell):
    if pd.isna(cell):
        return []
    return [x.strip() for x in str(cell).split("|") if x.strip()]


def has_exact(ids, target):
    return any(i == target for i in ids)


def has_prefix(ids, prefix):
    return any(i.startswith(prefix) for i in ids)


def has_stem(ids, stems):
    return any(any(i.startswith(s) for s in stems) for i in ids)


def qstars(q):
    if q < 1e-4:
        return "****"
    if q < 1e-3:
        return "***"
    if q < 1e-2:
        return "**"
    if q < 0.05:
        return "*"
    return ""


def make_figure2():
    plt.rcParams.update(BASE_RC)
    plt.rcParams.update({"font.size": 9})

    df = pd.read_excel(PROFILE_PATH)
    df["ids"] = df["producer_ids"].apply(split_ids)
    agora = df[df["Source"] == "AGORA2"].copy()
    bigg = df[df["Source"] == "BiGG"].copy()
    agora["genus"] = agora["Model"].str.split("_").str[0]

    candidates = {}
    for rid in AGORA_EXACT:
        candidates[rid] = agora["ids"].apply(lambda s, r=rid: has_exact(s, r))
    for label, prefix in AGORA_PREFIX.items():
        candidates[label] = agora["ids"].apply(lambda s, p=prefix: has_prefix(s, p))
    covered = tuple(AGORA_PREFIX.values())
    seen = set(AGORA_EXACT)
    all_ids = set()
    for lst in agora["ids"]:
        for i in lst:
            if i in seen or i.startswith(covered):
                continue
            all_ids.add(i)
    for rid in all_ids:
        candidates[rid] = agora["ids"].apply(lambda s, r=rid: has_exact(s, r))
    ranked = sorted(candidates, key=lambda k: candidates[k].mean(), reverse=True)
    reaction_cols = ranked[:5]
    for col in reaction_cols:
        agora[col] = candidates[col]

    counts = agora.groupby("genus").size().rename("n")
    genera = counts[counts >= 10].index.tolist()
    rows = []
    for g in genera:
        in_g = agora["genus"] == g
        n_g = int(in_g.sum())
        for col in reaction_cols:
            a = int((in_g & agora[col]).sum())
            b = n_g - a
            c = int((~in_g & agora[col]).sum())
            d = int((~in_g).sum()) - c
            odds, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
            rows.append({"genus": g, "reaction": col, "n_models": n_g,
                         "n_carrying": a, "prevalence": a / n_g,
                         "background_prevalence": c / (c + d) if (c + d) else np.nan,
                         "odds_ratio": odds, "p_value": p})
    stats_df = pd.DataFrame(rows)
    stats_df["q_value"] = multipletests(stats_df["p_value"], method="fdr_bh")[1]
    order = (stats_df.groupby("genus")["prevalence"].mean()
                     .sort_values(ascending=False).head(15).index.tolist())
    mat = (stats_df.pivot(index="genus", columns="reaction", values="prevalence")
                   .loc[order, reaction_cols] * 100)
    qmat = (stats_df.pivot(index="genus", columns="reaction", values="q_value")
                    .loc[order, reaction_cols])
    nmap = counts.loc[order]

    bigg_prev, agora_prev = {}, {}
    for label, stems in BIGG_STEMS.items():
        bigg_prev[label] = bigg["ids"].apply(lambda s, st=stems: has_stem(s, st)).mean() * 100
        agora_prev[label] = agora["ids"].apply(lambda s, st=stems: has_stem(s, st)).mean() * 100

    cp = pd.read_excel(COUPLING_PATH)
    cp = cp[(cp["P2_status"] == "optimal") & (cp["RQ_P1"] > 1.5)].copy()
    cp["genus"] = cp["Model"].str.replace(".xml", "", regex=False).str.split("_").str[0]
    dd = (cp[cp["genus"].isin(order)].groupby("genus")["dominant_producer"]
            .nunique().reindex(order).dropna().sort_values())
    drop = cp["dominant_drop_pct"].dropna().clip(-100, 100)

    ox = pd.read_excel(OXYGEN_PATH)
    obenefit = ox["o2_benefit_frac"] * 100

    fig = plt.figure(figsize=(12.5, 5.6))
    gs = fig.add_gridspec(2, 4, width_ratios=[1.5, 1.0, 1.1, 1.0],
                          height_ratios=[1, 1], wspace=0.62, hspace=0.62)
    axA = fig.add_subplot(gs[:, 0])   # heatmap, full height
    axB = fig.add_subplot(gs[0, 1])   # canonical decarboxylases
    axD = fig.add_subplot(gs[1, 1])   # producer response
    axC = fig.add_subplot(gs[:, 2])   # genus bars, full height
    axE = fig.add_subplot(gs[:, 3])   # oxygen histogram, full height

    # Panel A heatmap
    cmap = LinearSegmentedColormap.from_list(
        "mauve", ["#FFFFFF", "#D9C2CB", MAUVE, "#4A2A38"])
    im = axA.imshow(mat.values, cmap=cmap, vmin=0, vmax=100, aspect="auto")
    axA.set_xticks(range(len(reaction_cols)))
    axA.set_xticklabels(reaction_cols, rotation=45, ha="right")
    axA.set_yticks(range(len(order)))
    axA.set_yticklabels([f"{g} (n={nmap[g]})" for g in order], style="italic")
    for i, g in enumerate(order):
        for j, col in enumerate(reaction_cols):
            v = mat.loc[g, col]
            axA.text(j, i, f"{v:.0f}{qstars(qmat.loc[g, col])}", ha="center",
                     va="center", fontsize=7, color="white" if v > 55 else "black")
    axA.set_xticks(np.arange(-0.5, len(reaction_cols), 1), minor=True)
    axA.set_yticks(np.arange(-0.5, len(order), 1), minor=True)
    axA.grid(which="minor", color="white", linewidth=1.0)
    axA.tick_params(which="minor", length=0)
    cb = fig.colorbar(im, ax=axA, fraction=0.045, pad=0.015)
    cb.set_label("Prevalence (%)", fontsize=8)
    cb.outline.set_linewidth(0.8)
    axA.set_title("AGORA2", fontsize=10, pad=8)
    axA.text(-0.42, 1.02, "A", transform=axA.transAxes, fontsize=14,
             fontweight="bold", va="bottom")

    # Panel B canonical decarboxylases
    labels = list(BIGG_STEMS.keys())
    x = np.arange(len(labels))
    w = 0.38
    axB.bar(x - w / 2, [bigg_prev[l] for l in labels], w, facecolor=TEAL,
            edgecolor="black", linewidth=0.8, label="BiGG")
    axB.bar(x + w / 2, [agora_prev[l] for l in labels], w, facecolor=MAUVE,
            edgecolor="black", linewidth=0.8, label="AGORA2")
    axB.set_xticks(x)
    axB.set_xticklabels(labels)
    axB.set_ylabel("Significant CO$_2$\nproducer (%)", fontsize=7.5, labelpad=2)
    axB.set_ylim(0, 105)
    axB.spines[["top", "right"]].set_visible(False)
    axB.legend(frameon=False, fontsize=7, loc="upper right")
    axB.set_title("Canonical decarboxylases", fontsize=8.5, pad=6)
    axB.text(-0.32, 1.12, "B", transform=axB.transAxes, fontsize=14,
             fontweight="bold", va="bottom")

    # Panel D dominant producer response to the RQ cap
    axD.hist(drop, bins=40, facecolor=MAUVE, edgecolor="white", linewidth=0.4)
    axD.axvline(0, ls=":", c="black", lw=1)
    axD.axvline(100, ls="--", c="black", lw=1)
    axD.set_xlabel("CO$_2$ change in dominant\nproducer under RQ cap (%)",
                   fontsize=7.5)
    axD.set_ylabel("Models")
    axD.set_xlim(-100, 100)
    axD.spines[["top", "right"]].set_visible(False)
    axD.set_title("Producers not removed\none by one", fontsize=8.5, pad=6)
    axD.text(-0.20, 1.18, "D", transform=axD.transAxes, fontsize=14,
             fontweight="bold", va="bottom")

    # Panel C distinct dominant producers per genus
    axC.barh(range(len(dd)), dd.values, color=MAUVE, edgecolor="black",
             linewidth=0.8)
    axC.set_yticks(range(len(dd)))
    axC.set_yticklabels(dd.index, style="italic", fontsize=7)
    axC.set_xlabel("Count")
    axC.spines[["top", "right"]].set_visible(False)
    for i, v in enumerate(dd.values):
        axC.text(v + 0.1, i, str(int(v)), va="center", fontsize=7)
    axC.set_title("Distinct dominant CO$_2$\nproducers per genus",
                  fontsize=8.5, pad=6)
    axC.text(-0.30, 1.02, "C", transform=axC.transAxes, fontsize=14,
             fontweight="bold", va="bottom")

    # Panel E oxygen benefit histogram
    axE.hist(obenefit, bins=50, color=MAUVE, edgecolor="white", linewidth=0.4)
    axE.axvline(obenefit.median(), ls="--", c="black", lw=1)
    axE.set_xlabel("Growth gain from oxygen (%)", fontsize=7.5)
    axE.set_ylabel("Models")
    axE.spines[["top", "right"]].set_visible(False)
    axE.set_title("Growth barely responds\nto oxygen", fontsize=8.5, pad=6)
    axE.text(-0.30, 1.02, "E", transform=axE.transAxes, fontsize=14,
             fontweight="bold", va="bottom")

    fig.savefig(os.path.join(SCRIPT_FOLDER, "Figure2.png"),
                dpi=DPI_RASTER, bbox_inches="tight")
    plt.close(fig)

    with pd.ExcelWriter(os.path.join(SCRIPT_FOLDER, "Figure2_stats.xlsx")) as writer:
        stats_df.to_excel(writer, sheet_name="enrichment", index=False)
        mat.to_excel(writer, sheet_name="prevalence_matrix")
        dd.rename("distinct_dominant_producers").to_excel(
            writer, sheet_name="panelC_genus")
        drop.rename("dominant_drop_pct").to_excel(
            writer, sheet_name="panelD_response", index=False)
        obenefit.rename("o2_benefit_pct").to_excel(
            writer, sheet_name="panelE_oxygen", index=False)
    print("Figure2.png saved at 600 DPI.")


def main():
    for p in [SCREEN_PATH, PROFILE_PATH, COUPLING_PATH, OXYGEN_PATH]:
        if not os.path.exists(p):
            raise FileNotFoundError(f"Could not find:\n{p}")
    make_figure1()
    make_figure2()
    save_stats_workbook()
    print("DONE.")


if __name__ == "__main__":
    main()