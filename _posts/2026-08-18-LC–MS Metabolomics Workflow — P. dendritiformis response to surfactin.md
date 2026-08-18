# LC–MS Metabolomics Workflow — *P. dendritiformis* response to surfactin

This document records the LC–MS sample preparation, processing, and analysis
pipeline used for the surfactin-exposure metabolomics experiment, so the
workflow can be reproduced or reused for a similar experiment later. Some
sections are intentionally brief for now and will be filled in with more
detail (exact instrument parameters, software versions, parameter files,
etc.) over time — look for `> TODO` notes marking what's still missing.

## Table of contents

- [Overview](#overview)
- [1. Sample preparation](#1-sample-preparation)
  - [1.1 Biomass separation](#11-biomass-separation)
  - [1.2 Biomass extraction for LC–MS](#12-biomass-extraction-for-lcms)
  - [1.3 Media extraction for LC–MS](#13-media-extraction-for-lcms)
- [2. Data processing / annotation pipeline](#2-data-processing--annotation-pipeline)
- [3. Downstream analysis](#3-downstream-analysis)
- [4. Visualization](#4-visualization)
  - [4.1 Butterfly chart — DA features by chemical class](#41-butterfly-chart--da-features-by-chemical-class)
  - [4.2 Surfactin depletion / degradation-product formation](#42-surfactin-depletion--degradation-product-formation)
- [5. Open questions / things to complete](#5-open-questions--things-to-complete)

---

## Overview

*P. dendritiformis* was grown with and without surfactin, and sampled at
2, 12, and 20 h. At each time point, samples were split into a **medium**
fraction and a **biomass** fraction immediately after growth (before any
freeze/storage step), and each fraction was extracted separately for
untargeted LC–MS. **Downstream analysis in this repo uses the biomass
fraction.**

```mermaid
flowchart LR
    A["Culture\n(+/- surfactin, 2/12/20 h)"] --> B["Centrifuge\n0degC, 20000 x g, 20 min"]
    B --> C["Supernatant\n(medium fraction)"]
    B --> D["Pellet\n(biomass fraction)"]
    D --> E["MeOH extraction\n+ sonication"]
    C --> F["MeOH dilution"]
    E --> G["LC-MS\n(biomass samples)"]
    G --> H["XML conversion"]
    H --> I["MZmine\n(peak table)"]
    I --> J["SIRIUS\n(annotation prediction)"]
    I --> K["MetaboCensor\n(filtering, 880 features)"]
    J --> K
    K --> L["GNPS\n(annotation + network)"]
    L --> M["Cytoscape\n(network integration)"]
    K --> N["MetaboCano\n(DA analysis)"]
    N --> O["Per-timepoint DA Excel tables"]
```

> TODO: media fraction is currently archived at -80°C and not yet analyzed —
> add a section here if/when it's processed.

---

## 1. Sample preparation

Fractionation was performed **immediately at the sampling time point**
(2, 12, or 20 h), directly after growth and before storage at 4°C or -80°C.

### 1.1 Biomass separation

1. Vortex the breathing tube thoroughly.
2. Transfer the culture to an Eppendorf tube.
3. Centrifuge at 0°C, 20,000 × g for 20 min.
4. Carefully separate the supernatant (**medium fraction**) from the pellet
   (**biomass fraction**).

### 1.2 Biomass extraction for LC–MS

1. Add 100 µL cold methanol to the biomass pellet.
2. Vortex for 1 min.
3. Spin down briefly for 1 min.
4. Sonicate the sample on ice for 20 min at 40 kHz.
5. Dry the tube and place the sample overnight at -80°C.
6. Add water to reach a 50:50 methanol:water solution (100 µL methanol
   already present, so add 100 µL LC–MS-grade water).
7. Vortex for 1 min.
8. Centrifuge at 0°C, 20,000 × g for 20 min.
9. Transfer 150 µL of the supernatant to a clean Eppendorf tube.
10. Centrifuge again at 0°C, 20,000 × g for 20 min.
11. Transfer 100 µL of the supernatant to a glass LC–MS vial with an insert.
12. If needed, gently tap the vial on the bench to remove air bubbles before
    analysis.

### 1.3 Media extraction for LC–MS

> Not yet used downstream — analysis in this repo works from the biomass
> samples only. Kept here for completeness / future use.

1. Dilute 1:1 media and 100% methanol (500 µL media + 500 µL 100% methanol).
2. Centrifuge at 0°C, 20,000 × g for 20 min.
3. Take 800 µL of supernatant and place in a clean Eppendorf tube.
4. Centrifuge at 0°C, 20,000 × g for 20 min.
5. Place 600 µL in a glass vial, label it, and store at -80°C until use.

> TODO: instrument/column details, gradient, injection volume, ionization
> mode, etc.

---

## 2. Data processing / annotation pipeline

| Step | Tool | Purpose |
|---|---|---|
| 1 | XML conversion | Convert raw instrument files to `.mzML` |
| 2 | MZmine | Feature detection / alignment → peak table |
| 3 | SIRIUS | Formula + structure-class predictions per feature (fed a MZmine export formatted for SIRIUS) |
| 4 | MetaboCensor | Filters the MZmine peak table using the SIRIUS output → **880 features retained** |
| 5 | GNPS | Annotation + molecular networking, run on the filtered feature set |
| 6 | Cytoscape | Integrates GNPS + SIRIUS outputs into the final molecular network |
| 7 | MetaboCano | Differential abundance (DA) analysis on the filtered peak table → per-time-point Excel DA tables (the input to the scripts below) |

> TODO: software versions, MZmine parameter set / batch file, SIRIUS
> version + settings, GNPS job link(s), MetaboCano settings (this is where
> the padj < 0.05 / |log2FC| > 1 significance threshold is applied).

---

## 3. Downstream analysis

Two custom-QC decisions were made on top of the pipeline output, worth
recording for reproducibility:

- **Normalization for cross-time-point comparisons** (used for the surfactin
  depletion figure, §4.2): per-sample scaling factor computed from the
  median of all OTHER detected features (i.e. excluding surfactin and its
  degradation products themselves, to avoid circularity), since samples
  across time points are not otherwise directly comparable the way
  within-time-point treated-vs-untreated samples are.
- **Manual peak-shape QC**: a small number of low-intensity "peaks" reported
  by the automated feature finder for the degradation products, in untreated
  samples, were manually inspected in El Maven and found to be non-Gaussian
  (single-scan, triangular/spike-shaped) and absent from both blank controls
  (LB-only, solvent-only) — consistent with picking artifacts rather than
  real detections. These specific values were excluded / treated as ND (see
  `MANUAL_ND_OVERRIDES` in `scripts/surfactin_degradation.py`).
  > TODO: carry this exact exclusion criterion into the thesis Methods
  > section, worded along the lines of: *"Peaks lacking a Gaussian-shaped
  > chromatographic elution profile and absent from both blank controls were
  > excluded and treated as not detected, regardless of automated
  > peak-picking output."*

---

## 4. Visualization

### 4.1 Butterfly chart — DA features by chemical class

Horizontal diverging ("butterfly") bar chart: one panel per time point, one
row per chemical classification (class / pathway / superclass — configurable),
bars extending right for features more abundant in +surfactin samples and left
for features less abundant. The same set of categories, in the same order, is
shown in every panel (so absence at a given time point is visible as an empty
row rather than a missing category).

Input: the per-time-point tabs (`2hr`, `12hr`, `20hr`) of the MetaboCano DA
summary workbook.

<!-- TODO: drop the exported PNG(s) here, e.g.: -->
<!-- ![Butterfly chart](./figures/butterfly_chart.png) -->

```python
"""
butterfly_chart.py

Builds a horizontal diverging ("butterfly") bar chart summarizing differentially
abundant (DA) LC-MS features by chemical classification, at each sampling time
point. For each class, a bar extends RIGHT for the number of features MORE
abundant in surfactin-treated samples, and LEFT for the number of features LESS
abundant in surfactin-treated samples.

INPUT FILE REQUIREMENTS
------------------------
This script reads the per-time-point tabs of the LC-MS summary workbook
(e.g. "2hr", "12hr", "20hr" in DA_Peak_Suammary_Table_LCMS.xlsx), NOT the
"ALL differencially abaundant mz" tab. This is because the fine-grained
classification columns (NPC#pathway, NPC#superclass, ClassyFire#superclass,
etc.) only live in the per-time-point tabs, and each DA feature can appear on
MULTIPLE rows there (one row per candidate molecular formula from SIRIUS,
ranked by "formulaRank"). This script automatically collapses each feature
down to a single row (its top-ranked / formulaRank == 1 candidate) before
counting, so you never double-count a feature.

The coarser "*_stats" columns (NPC#class_stats, ClassyFire#class_stats) are
already one-value-per-feature in the raw file, so they are unaffected by this
collapsing step, but it does not hurt to route them through the same code path.

HOW TO CHOOSE A CLASSIFIER
---------------------------
Set CLASSIFIER_COLUMN below to the exact column name you want to group by.
To see what's available, run this script once with PRINT_AVAILABLE_COLUMNS =
True and nothing else will happen — it just lists the column names found in
your file so you can copy-paste the exact one you want. Typical choices,
from coarsest to finest:
    "NPC#pathway"              (very coarse: e.g. "Amino acids and Peptides")
    "NPC#superclass"
    "NPC#class_sirius"         (fine-grained, matches "NPC#class_stats"-ish detail)
    "NPC#class_stats"          (the class used elsewhere in your DA summary table)
    "ClassyFire#superclass"
    "ClassyFire#class_sirius"
    "ClassyFire#class_stats"
The coarser the classifier, the fewer bars you'll get and the more features
will typically land in each one (more statistically meaningful bars, less
fine chemical detail). The finer the classifier, the more bars you'll get,
but many will be built from only 1-2 features -- interpret with caution.
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")  # comment this out if you want an interactive window
import matplotlib.pyplot as plt

# =============================================================================
# ------------------------------ USER SETTINGS -------------------------------
# =============================================================================

# ---- Input / output paths --------------------------------------------------
INPUT_XLSX = "/mnt/project/DA_Peak_Suammary_Table_LCMS.xlsx"   # <-- path to your workbook
OUTPUT_PATH = "/home/claude/figs/butterfly_chart.png"          # <-- where to save the figure
# You can change the extension to .pdf or .svg for a vector version.

# Sheet name for each time point (edit if your sheet names ever change)
TIMEPOINT_SHEETS = {
    "2 h": "2hr",
    "12 h": "12hr",
    "20 h": "20hr",
}

# ---- Classifier choice ------------------------------------------------------
CLASSIFIER_COLUMN = "NPC#pathway"     # <-- change to any column name listed below
PRINT_AVAILABLE_COLUMNS = False       # <-- set True to just print column names and exit

# ---- Significance source -----------------------------------------------------
# By default we trust the "Significant__<tp>_(+)srf / <tp>_(-)srf" boolean column
# that is already in the file (adj. p < 0.05 and |log2FC| > 1, per the Methods).
# The corresponding fold-change column name is built automatically per time point.
SIGNIFICANT_COL_TEMPLATE = "Significant__{tp}_(+)srf / {tp}_(-)srf"
FC_COL_TEMPLATE = "FC__{tp}_(+)srf / {tp}_(-)srf"

# ---- Not-provided / unclassified features ------------------------------------
INCLUDE_NOT_PROVIDED = False   # <-- True = draw a "Not provided" bar, False = drop them
NOT_PROVIDED_LABEL = "Not provided"

# ---- Colors -------------------------------------------------------------------
UP_COLOR = "#d95f02"     # bars pointing right: more abundant in +surfactin
DOWN_COLOR = "#1b9e77"   # bars pointing left:  less abundant in +surfactin (i.e. more in untreated)
BAR_EDGE_COLOR = "white"
GRIDLINE_COLOR = "#dddddd"

# ---- Layout / sizing ------------------------------------------------------
FIGURE_TITLE = "Distribution of differentially abundant LC-MS features"
FIGSIZE_PER_PANEL = (5, 5)   # (width, height) inches, multiplied across panels
BAR_HEIGHT = 0.7
FONT_SIZE_LABELS = 10
FONT_SIZE_TITLE = 13

# Sort bars by total feature count (largest at top) or alphabetically
SORT_BARS_BY = "count"   # "count" or "alphabetical"

# Show the SAME set of categories, in the SAME order, in every panel -- if a
# category only has DA features at one time point, it still gets a row (with
# a zero-length bar) in the other panels, rather than only appearing where it
# has data. Set to False to restore the old behavior (each panel only shows
# its own categories, independently sorted).
SHARE_CATEGORIES_ACROSS_PANELS = True

# =============================================================================
# ------------------------------ CORE FUNCTIONS ------------------------------
# =============================================================================


def load_timepoint_table(xlsx_path, sheet_name):
    """Read one per-time-point tab from the workbook."""
    return pd.read_excel(xlsx_path, sheet_name=sheet_name)


def collapse_to_top_candidate(df):
    """
    Collapse a per-time-point table (which can have multiple rows per feature,
    one per candidate molecular formula) down to a single row per feature id,
    keeping the row with the lowest (best) formulaRank. Features with no
    formula candidates at all (formulaRank is NaN) are kept as-is.
    """
    df = df.copy()
    # Push NaN formulaRank to the bottom so a real top candidate is preferred
    # when one exists, but a classless feature still survives with one row.
    df["_sort_rank"] = df["formulaRank"].fillna(np.inf)
    df = df.sort_values(["id", "_sort_rank"])
    df = df.drop_duplicates(subset="id", keep="first")
    return df.drop(columns="_sort_rank")


def get_class_counts(df, tp_key, classifier_col, include_not_provided):
    """
    Given a collapsed (one-row-per-feature) table for one time point, return a
    DataFrame indexed by class, with columns 'up' and 'down' counting
    significant features whose fold-change is positive / negative.
    """
    sig_col = SIGNIFICANT_COL_TEMPLATE.format(tp=tp_key)
    fc_col = FC_COL_TEMPLATE.format(tp=tp_key)

    sub = df[df[sig_col] == True].copy()  # noqa: E712 (explicit True check is intentional)

    sub[classifier_col] = sub[classifier_col].fillna(NOT_PROVIDED_LABEL)
    if not include_not_provided:
        sub = sub[sub[classifier_col] != NOT_PROVIDED_LABEL]

    sub["direction"] = np.where(sub[fc_col] > 0, "up", "down")

    counts = (
        sub.groupby([classifier_col, "direction"])
        .size()
        .unstack(fill_value=0)
    )
    for col in ("up", "down"):
        if col not in counts.columns:
            counts[col] = 0
    return counts[["up", "down"]]


def sort_classes(counts):
    if SORT_BARS_BY == "count":
        order = (counts["up"] + counts["down"]).sort_values(ascending=True).index
        return counts.loc[order]
    else:
        return counts.sort_index(ascending=False)


def build_shared_category_order(all_counts):
    """
    Union of category labels seen across every time point, sorted once so the
    same order can be applied to every panel. When SORT_BARS_BY == "count",
    categories are ranked by their TOTAL count summed across all time points
    (so a category that is only large at one time point still lands in a
    sensible position rather than being re-sorted panel by panel).
    """
    combined = pd.concat(all_counts.values())
    totals = combined.groupby(combined.index).sum()
    if SORT_BARS_BY == "count":
        order = (totals["up"] + totals["down"]).sort_values(ascending=True).index
    else:
        order = totals.sort_index(ascending=False).index
    return order


def reindex_to_shared_categories(counts, category_order):
    """Reindex one time point's counts to the shared category list, filling
    missing categories with 0 (i.e. a bar of zero length in both directions)."""
    return counts.reindex(category_order, fill_value=0)


def plot_butterfly(all_counts, timepoint_labels):
    """
    all_counts: dict of {timepoint_label: counts_dataframe}
    Draws one horizontal-diverging-bar panel per time point, side by side.
    """
    n_panels = len(timepoint_labels)
    fig, axes = plt.subplots(
        1, n_panels,
        figsize=(FIGSIZE_PER_PANEL[0] * n_panels, FIGSIZE_PER_PANEL[1]),
        sharex=False,
    )
    if n_panels == 1:
        axes = [axes]

    # Shared x-limit across panels so bar lengths are visually comparable
    panel_maxima = []
    for counts in all_counts.values():
        panel_maxima.append(counts["up"].max() if len(counts) else 0)
        panel_maxima.append(counts["down"].max() if len(counts) else 0)
    max_val = max(panel_maxima + [1])  # the +[1] avoids a zero-width axis if all panels are empty

    if SHARE_CATEGORIES_ACROSS_PANELS:
        shared_order = build_shared_category_order(all_counts)

    for ax, tp_label in zip(axes, timepoint_labels):
        if SHARE_CATEGORIES_ACROSS_PANELS:
            counts = reindex_to_shared_categories(all_counts[tp_label], shared_order)
        else:
            counts = sort_classes(all_counts[tp_label])
        y_pos = np.arange(len(counts))

        ax.barh(y_pos, counts["up"], height=BAR_HEIGHT,
                color=UP_COLOR, edgecolor=BAR_EDGE_COLOR,
                label="More abundant (+surfactin)")
        ax.barh(y_pos, -counts["down"], height=BAR_HEIGHT,
                color=DOWN_COLOR, edgecolor=BAR_EDGE_COLOR,
                label="Less abundant (+surfactin)")

        ax.set_yticks(y_pos)
        ax.set_yticklabels(counts.index, fontsize=FONT_SIZE_LABELS)
        ax.axvline(0, color="black", linewidth=0.8)
        ax.set_xlim(-max_val - 1, max_val + 1)
        ax.set_xlabel("Number of features")
        ax.set_title(tp_label, fontsize=FONT_SIZE_TITLE, fontweight="bold")
        ax.grid(axis="x", color=GRIDLINE_COLOR, linewidth=0.6, zorder=0)
        ax.set_axisbelow(True)

        # Symmetric absolute-value x tick labels (so "-4" reads as "4")
        ticks = ax.get_xticks()
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(abs(int(t))) for t in ticks])

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2,
               bbox_to_anchor=(0.5, -0.05), fontsize=11)
    fig.suptitle(FIGURE_TITLE, fontsize=FONT_SIZE_TITLE + 2, y=1.03)
    plt.tight_layout()
    return fig


# =============================================================================
# ---------------------------------- MAIN ------------------------------------
# =============================================================================

def main():
    if PRINT_AVAILABLE_COLUMNS:
        first_sheet = next(iter(TIMEPOINT_SHEETS.values()))
        df = load_timepoint_table(INPUT_XLSX, first_sheet)
        print(f"Columns available in sheet '{first_sheet}':\n")
        for c in df.columns:
            print(f"  {c!r}")
        return

    all_counts = {}
    for tp_label, sheet_name in TIMEPOINT_SHEETS.items():
        tp_key = tp_label.replace(" ", "")  # "2 h" -> "2h", to match column templates
        raw = load_timepoint_table(INPUT_XLSX, sheet_name)
        collapsed = collapse_to_top_candidate(raw)
        counts = get_class_counts(collapsed, tp_key, CLASSIFIER_COLUMN, INCLUDE_NOT_PROVIDED)
        all_counts[tp_label] = counts

        # Small console summary so you can sanity-check before opening the figure
        n_up = counts["up"].sum()
        n_down = counts["down"].sum()
        print(f"[{tp_label}] classified DA features: {n_up + n_down} "
              f"({n_up} up, {n_down} down) across {len(counts)} classes "
              f"using '{CLASSIFIER_COLUMN}'")

    fig = plot_butterfly(all_counts, list(TIMEPOINT_SHEETS.keys()))
    fig.savefig(OUTPUT_PATH, dpi=300, bbox_inches="tight")
    print(f"\nSaved figure to: {OUTPUT_PATH}")


if __name__ == "__main__":
    main()

```

### 4.2 Surfactin depletion / degradation-product formation

Tracks intact surfactin (C15, as the representative/dominant chain length in
the surfactin preparation used — all chain lengths are assumed to undergo the
same degradation process) and its two known degradation products
(lipopeptidic C15 and the peptidic fragment) across time points and
conditions, after per-sample normalization against the broader untargeted
feature background (see §3).

Input: (1) an El Maven targeted-extraction CSV for surfactin + degradation
products (per-sample, per-replicate peak areas), and (2) the full untargeted
aligned feature table (GNPS/MZmine quant export) used as the normalization
background.

<!-- TODO: drop the exported PNG here, e.g.: -->
<!-- ![Surfactin degradation](./figures/surfactin_degradation.png) -->

```python
"""
surfactin_degradation.py

Tracks intact surfactin (C15) and its two known degradation products
(lipopeptidic C15 and peptidic fragment) across time points and conditions,
after normalizing each sample for overall extraction/injection loading using
the broader untargeted feature table as a normalization background.

WHY NORMALIZE ACROSS TIME POINTS
---------------------------------
Within one time point, treated vs. untreated samples were extracted/run
together, so raw peak areas are directly comparable. Across time points,
technical loading differences (extraction yield, injection amount) are not
automatically cancelled out, so a per-sample normalization factor is applied
before comparing 2 h vs 12 h vs 20 h. The normalization factor is computed
from the "background" of ALL OTHER detected features, deliberately EXCLUDING
surfactin and its degradation products themselves -- otherwise you'd be
dividing surfactin's signal by a total that includes surfactin, which biases
the very trend you're trying to measure.

Two background-normalization estimators are offered:
    "median" (default, recommended) - robust to a handful of very large,
        treatment-responsive peaks (which you have -- e.g. the enriched
        lipopeptide-like family) dominating a simple sum.
    "sum"    - classic total-ion-current-style normalization; more standard,
        more sensitive to a few big peaks.
Run both (just flip NORMALIZATION_METHOD) and confirm the surfactin
trajectory looks the same either way -- if it does, either is defensible to
report.

WHAT THIS DOES **NOT** CORRECT FOR
------------------------------------
- Cross-compound comparison: normalization here only makes samples of the
  SAME compound comparable to each other across time/condition. Different
  compounds (e.g. surfactin vs. the peptidic fragment) still ionize with
  different efficiency, so their absolute intensities are NOT on a common
  scale -- do not compare bar heights between panels quantitatively, only
  the shape of each compound's own trajectory.
- Biomass: this deliberately reports signal per fixed extraction/injection
  volume, NOT per cell -- see prior discussion. Do not normalize to OD/CFU
  for this figure, since the biological question is "how much surfactin is
  present in the environment", not "how much per cell".
- Extraction efficiency variability between individual replicate cultures
  (would require a spiked internal standard, which was not used here).

INPUT FILES
-----------
1. TARGET_COMPOUNDS_CSV: El Maven-exported per-sample peak areas for
   surfactin and its degradation products (one row per compound/chain
   length, one column per sample). Expects a "compound" column and sample
   columns matching the pattern used in this project, e.g.:
       biomass_20h_+srf_e_G-E5_1_6437
   (time point, +/-srf, replicate letter a-e, plus a run/well identifier).

2. BACKGROUND_FEATURES_CSV: the full untargeted aligned feature table
   (e.g. GNPS/MZmine quant table), one row per feature, one column per
   sample with a ".mzML Peak area" suffix. This is the background used to
   compute the per-sample normalization factor.
"""

import re
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# =============================================================================
# ------------------------------ USER SETTINGS -------------------------------
# =============================================================================

# ---- Input / output paths --------------------------------------------------
TARGET_COMPOUNDS_CSV = "/mnt/user-data/uploads/surfactin_and_products.csv"
BACKGROUND_FEATURES_CSV = "/mnt/user-data/uploads/mz_output_iimn_gnps_quant_filtered.csv"
OUTPUT_PATH = "/home/claude/figs/surfactin_degradation.png"
OUTPUT_TABLE_PATH = "/home/claude/figs/surfactin_degradation_normalized_values.csv"  # set to None to skip

# ---- Which compounds to plot ------------------------------------------------
# Keys are the exact "compound" values in TARGET_COMPOUNDS_CSV; values are the
# panel titles used in the figure. Order here = left-to-right panel order.
COMPOUNDS_TO_PLOT = {
    "Surfactin C15": "Surfactin (C15)",
    "Lipopetidic C15": "Lipopeptidic degradation product (C15)",
    "Peptidic": "Peptidic degradation product",
}

# ---- Manual QC overrides: force specific (compound, sample) cells to ND -----
# Some low-intensity "peaks" picked up by the automated feature finder turned
# out, on manual inspection in El Maven, to be non-Gaussian (triangular /
# spike-shaped, single-scan) artifacts rather than real chromatographic
# elution -- and they were absent from both blanks (control_LB, solvent
# control), consistent with a picking artifact rather than real trace signal.
# These specific cells are therefore zeroed out (treated as not detected)
# BEFORE normalization/plotting. This list should stay a manually-curated,
# individually-inspected set -- do not turn this into a blanket intensity
# threshold without re-checking peak shape, since some genuinely small real
# peaks may look similar in raw intensity alone.
#
# Format: {compound_name: [sample_column_name, ...]}
MANUAL_ND_OVERRIDES = {
    "Peptidic": [
        "biomass_2h_-srf_a_G-B5_1_6410",
        "biomass_2h_-srf_c_G-C8_1_6422",
        "biomass_20h_-srf_b_G-C6_1_6420",
        "biomass_20h_-srf_e_G-E6_1_6438",
    ],
    "Lipopetidic C15": [
        "biomass_20h_-srf_a_G-B9_1_6414",
        "biomass_20h_-srf_b_G-C6_1_6420",
        "biomass_20h_-srf_c_G-D3_1_6426",
        "biomass_20h_-srf_e_G-E6_1_6438",
    ],
}
# NOTE FOR THE THESIS TEXT: document this exclusion criterion explicitly in
# the Methods, e.g. "Peaks lacking a Gaussian-shaped chromatographic elution
# profile (i.e. single-scan, triangular/spike-shaped signals) and absent from
# both blank controls were excluded and treated as not detected, regardless
# of the automated peak-picking output."

# ---- Compounds to EXCLUDE from the normalization background -----------------
# All rows in TARGET_COMPOUNDS_CSV are excluded from the background by default
# (matched to BACKGROUND_FEATURES_CSV by m/z, see MZ_TOLERANCE_PPM below) --
# not just the ones you chose to plot -- since ALL chain-length variants of
# surfactin / its products are treatment-responsive and would bias the factor.
EXCLUDE_ALL_TARGET_ROWS_FROM_BACKGROUND = True
MZ_TOLERANCE_PPM = 15  # matching tolerance between the two files' m/z values

# ---- Normalization method ----------------------------------------------------
NORMALIZATION_METHOD = "median"  # "median" (default/robust) or "sum" (classic TIC-style)

# ---- Sample groups to show ----------------------------------------------------
TIMEPOINTS = ["2h", "12h", "20h"]         # must match the prefixes in your sample names
TIMEPOINT_LABELS = {"2h": "2 h", "12h": "12 h", "20h": "20 h"}
CONDITIONS = ["+srf", "-srf"]             # must match the tokens in your sample names
CONDITION_LABELS = {"+srf": "Surfactin-treated", "-srf": "Untreated"}
INCLUDE_CONTROL_SAMPLES = True            # plot control_LB / solvent_control as reference points

# ---- Colors -------------------------------------------------------------------
CONDITION_COLORS = {
    "+srf": "#d95f02",
    "-srf": "#7570b3",
}
CONTROL_COLOR = "#999999"
ERRORBAR_CAPSIZE = 4

# ---- Plot options ---------------------------------------------------------
FIGSIZE_PER_PANEL = (5, 4.5)
LOG_SCALE_Y = True   # recommended: surfactin/products span orders of magnitude
FONT_SIZE_TITLE = 12

# ---- Handling true non-detects (mean == 0) on a log axis --------------------
# A value of exactly 0 cannot be plotted on a log scale and will simply vanish,
# which silently misrepresents "not detected" as "no data". Instead, zero
# means are drawn at a small floor value with an open marker and an "ND" label
# so the reader can see where compound was and wasn't detected.
ND_LABEL = "ND"
ND_FLOOR_FRACTION = 0.05  # floor plotted at this fraction of the panel's smallest real (>0) mean

# =============================================================================
# ------------------------------ CORE FUNCTIONS ------------------------------
# =============================================================================

# Regex to parse sample names like:
#   biomass_20h_+srf_e_G-E5_1_6437            (target compounds file)
#   biomass_20h_+srf_e_G-E5_1_6437.mzML Peak area   (background features file)
SAMPLE_PATTERN = re.compile(
    r"biomass_(?P<timepoint>\d+h)_(?P<condition>[+-]srf)_(?P<replicate>[a-z])_"
)
CONTROL_PATTERN = re.compile(r"^(control_LB|sovent_control|solvent_control)")


def clean_background_colname(col):
    """Strip the MZmine/GNPS '.mzML Peak area' suffix so names line up with
    the target-compound file's sample columns."""
    return col.replace(".mzML Peak area", "").strip()


def parse_sample_name(name):
    """Return (timepoint, condition, replicate) or ('control', None, None)."""
    if CONTROL_PATTERN.match(name):
        return "control", None, name
    m = SAMPLE_PATTERN.search(name)
    if m:
        return m.group("timepoint"), m.group("condition"), m.group("replicate")
    return None, None, None


def load_background_table(path):
    df = pd.read_csv(path)
    df = df.rename(columns={c: clean_background_colname(c) for c in df.columns})
    return df


def load_target_table(path):
    df = pd.read_csv(path)
    return df


def apply_manual_nd_overrides(target_df, overrides):
    """Zero out specific (compound, sample) cells identified by manual peak-shape
    inspection as artifacts rather than real detections. Applied to raw values,
    before normalization, so the override is visible in the exported normalized
    table too (as a true zero, not just a plotting-time fudge)."""
    df = target_df.copy()
    for compound, sample_cols in overrides.items():
        mask = df["compound"] == compound
        if not mask.any():
            print(f"Warning: MANUAL_ND_OVERRIDES compound {compound!r} not found in target file.")
            continue
        for col in sample_cols:
            if col not in df.columns:
                print(f"Warning: MANUAL_ND_OVERRIDES sample {col!r} not found for {compound!r}.")
                continue
            df.loc[mask, col] = 0.0
    return df


def get_sample_columns(df, exclude_non_sample=("row ID", "row m/z", "row retention time",
                                                 "row ion mobility", "row ion mobility unit",
                                                 "row CCS", "correlation group ID",
                                                 "annotation network number", "best ion",
                                                 "auto MS2 verify", "identified by n=",
                                                 "partners", "neutral M mass",
                                                 "label", "metaGroupId", "groupId",
                                                 "goodPeakCount", "medMz", "medRt",
                                                 "maxQuality", "adductName", "isotopeLabel",
                                                 "compound", "compoundId", "formula",
                                                 "expectedRtDiff", "ppmDiff", "parent")):
    return [c for c in df.columns if c not in exclude_non_sample]


def build_exclusion_mz_list(target_df):
    """m/z values (from the target compound file) to exclude from the
    normalization background, so surfactin/degradation products don't bias
    their own normalization factor."""
    mz_col = "medMz" if "medMz" in target_df.columns else "mz"
    return target_df[mz_col].dropna().unique().tolist()


def compute_normalization_factors(background_df, exclusion_mz_list, sample_cols,
                                   ppm_tolerance, method):
    """
    Returns a pandas Series indexed by sample name: a scaling factor such
    that normalized_value = raw_value / factor. Factors are centered so the
    average factor across samples is 1 (i.e. this rescales relative loading,
    it does not change the overall order of magnitude of your data).
    """
    df = background_df.copy()

    if exclusion_mz_list:
        keep_mask = pd.Series(True, index=df.index)
        for target_mz in exclusion_mz_list:
            tol = target_mz * ppm_tolerance / 1e6
            keep_mask &= ~df["row m/z"].between(target_mz - tol, target_mz + tol)
        df = df[keep_mask]

    per_sample = df[sample_cols]

    if method == "median":
        raw_factors = per_sample.median(axis=0)
    elif method == "sum":
        raw_factors = per_sample.sum(axis=0)
    else:
        raise ValueError(f"Unknown NORMALIZATION_METHOD: {method!r}")

    # Center factors around 1 so normalized values stay in roughly the same
    # order of magnitude as the raw peak areas (easier to sanity-check/report).
    factors = raw_factors / raw_factors.mean()
    return factors


def normalize_target_table(target_df, norm_factors, sample_cols):
    """Divide every sample column of the target-compound table by that
    sample's normalization factor."""
    out = target_df.copy()
    for col in sample_cols:
        if col in norm_factors.index:
            out[col] = out[col] / norm_factors[col]
        else:
            out[col] = np.nan  # sample present in target file but not in background file
    return out


def long_format(target_df_norm, compound_name, sample_cols):
    """Melt one compound's row into a tidy long-format table:
    sample, timepoint, condition, replicate, value."""
    row = target_df_norm[target_df_norm["compound"] == compound_name]
    if row.empty:
        raise ValueError(f"Compound {compound_name!r} not found in target file.")
    row = row.iloc[0]

    records = []
    for col in sample_cols:
        tp, cond, rep = parse_sample_name(col)
        records.append({
            "sample": col, "timepoint": tp, "condition": cond,
            "replicate": rep, "value": row[col],
        })
    return pd.DataFrame(records)


def summarize(long_df):
    """Mean +/- SEM per timepoint x condition (biological samples only)."""
    bio = long_df[long_df["timepoint"] != "control"]
    summary = (
        bio.groupby(["timepoint", "condition"])["value"]
        .agg(["mean", "std", "count"])
        .reset_index()
    )
    summary["sem"] = summary["std"] / np.sqrt(summary["count"])
    return summary


def plot_compounds(all_long, all_summary, timepoints, timepoint_labels,
                    conditions, condition_labels, include_controls):
    n_panels = len(COMPOUNDS_TO_PLOT)
    fig, axes = plt.subplots(1, n_panels,
                              figsize=(FIGSIZE_PER_PANEL[0] * n_panels, FIGSIZE_PER_PANEL[1]))
    if n_panels == 1:
        axes = [axes]

    x_pos = np.arange(len(timepoints))

    for ax, (compound, title) in zip(axes, COMPOUNDS_TO_PLOT.items()):
        summary = all_summary[compound]

        # Determine a floor value for this panel from its smallest nonzero mean,
        # so "not detected" points render as a visible marker near the axis
        # floor instead of disappearing off a log scale.
        nonzero_means = summary.loc[summary["mean"] > 0, "mean"]
        floor_value = (nonzero_means.min() * ND_FLOOR_FRACTION) if len(nonzero_means) else 1.0

        for i, cond in enumerate(conditions):
            sub = summary[summary["condition"] == cond].set_index("timepoint").reindex(timepoints)
            offset = (i - (len(conditions) - 1) / 2) * 0.15

            is_nd = sub["mean"].fillna(0) == 0
            plot_vals = sub["mean"].where(~is_nd, floor_value)

            # Detected points: normal marker + error bar
            ax.errorbar(
                x_pos[~is_nd.values] + offset, plot_vals[~is_nd.values],
                yerr=sub["sem"][~is_nd.values],
                marker="o", markersize=6, linewidth=2, capsize=ERRORBAR_CAPSIZE,
                color=CONDITION_COLORS[cond], label=condition_labels[cond],
            )
            # Connect the line across ND points too, but draw them as open markers, no error bar
            ax.plot(x_pos + offset, plot_vals, linestyle="-", linewidth=1,
                     color=CONDITION_COLORS[cond], alpha=0.5, zorder=1)
            if is_nd.any():
                ax.scatter(x_pos[is_nd.values] + offset, plot_vals[is_nd.values],
                           facecolors="white", edgecolors=CONDITION_COLORS[cond],
                           marker="o", s=36, zorder=3)
                for xi, yi in zip(x_pos[is_nd.values], plot_vals[is_nd.values]):
                    ax.annotate(ND_LABEL, (xi + offset, yi), textcoords="offset points",
                                xytext=(0, -12), ha="center", fontsize=8, color=CONDITION_COLORS[cond])

        if include_controls:
            long_df = all_long[compound]
            ctrl = long_df[long_df["timepoint"] == "control"]
            if not ctrl.empty:
                ax.axhline(ctrl["value"].mean(), color=CONTROL_COLOR,
                           linestyle="--", linewidth=1, label="Control (LB / solvent)")

        ax.set_xticks(x_pos)
        ax.set_xticklabels([timepoint_labels[t] for t in timepoints])
        ax.set_title(title, fontsize=FONT_SIZE_TITLE, fontweight="bold")
        ax.set_ylabel("Normalized peak area" + (" (log scale)" if LOG_SCALE_Y else ""))
        if LOG_SCALE_Y:
            ax.set_yscale("log")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.05))
    fig.suptitle("Surfactin depletion and degradation-product formation over time",
                 fontsize=FONT_SIZE_TITLE + 2, y=1.03)
    plt.tight_layout()
    return fig


# =============================================================================
# ---------------------------------- MAIN ------------------------------------
# =============================================================================

def main():
    background_df = load_background_table(BACKGROUND_FEATURES_CSV)
    target_df = load_target_table(TARGET_COMPOUNDS_CSV)
    target_df = apply_manual_nd_overrides(target_df, MANUAL_ND_OVERRIDES)

    sample_cols_bg = get_sample_columns(background_df)
    sample_cols_target = get_sample_columns(target_df)
    # Only normalize/plot samples present in BOTH files
    sample_cols = [c for c in sample_cols_target if c in sample_cols_bg]
    missing = set(sample_cols_target) - set(sample_cols_bg)
    if missing:
        print(f"Warning: {len(missing)} sample column(s) in the target file "
              f"were not found in the background file and will be skipped:")
        for m in sorted(missing):
            print(f"    {m}")

    exclusion_mz_list = build_exclusion_mz_list(target_df) if EXCLUDE_ALL_TARGET_ROWS_FROM_BACKGROUND else []
    norm_factors = compute_normalization_factors(
        background_df, exclusion_mz_list, sample_cols, MZ_TOLERANCE_PPM, NORMALIZATION_METHOD
    )
    print("Per-sample normalization factors (should scatter around 1.0):")
    print(norm_factors.round(3).to_string())

    target_df_norm = normalize_target_table(target_df, norm_factors, sample_cols)

    if OUTPUT_TABLE_PATH:
        target_df_norm.to_csv(OUTPUT_TABLE_PATH, index=False)
        print(f"\nSaved normalized target-compound table to: {OUTPUT_TABLE_PATH}")

    all_long, all_summary = {}, {}
    for compound in COMPOUNDS_TO_PLOT:
        long_df = long_format(target_df_norm, compound, sample_cols)
        all_long[compound] = long_df
        all_summary[compound] = summarize(long_df)
        print(f"\n--- {compound} ---")
        print(all_summary[compound].to_string(index=False))

    fig = plot_compounds(all_long, all_summary, TIMEPOINTS, TIMEPOINT_LABELS,
                          CONDITIONS, CONDITION_LABELS, INCLUDE_CONTROL_SAMPLES)
    fig.savefig(OUTPUT_PATH, dpi=300, bbox_inches="tight")
    print(f"\nSaved figure to: {OUTPUT_PATH}")


if __name__ == "__main__":
    main()

```

---

## 5. Open questions / things to complete

- [ ] Media fraction analysis (currently archived, not processed)
- [ ] Instrument / LC method details (column, gradient, ionization mode)
- [ ] MZmine parameter file / version
- [ ] SIRIUS version + settings
- [ ] GNPS job link(s) / network parameters
- [ ] MetaboCano settings and exact significance thresholds used
- [ ] Confirm chain-length summation vs. C15-only decision for surfactin
      quantification (currently C15-only, see §4.2)
- [ ] Add exported figures to `figures/` and link them above
- [ ] Carry the manual ND peak-shape exclusion criterion into the thesis
      Methods text (see §3)
