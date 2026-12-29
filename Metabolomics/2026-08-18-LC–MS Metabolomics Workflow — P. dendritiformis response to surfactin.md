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
- [2. Data processing / annotation pipeline](#2-data-processing--annotation-pipeline)
- [3. Peak-area QC](#3-peak-area-qc)
- [4. Surfactin depletion and degradation-product formation](#4-surfactin-depletion-and-degradation-product-formation)
- [5. Open questions / things to complete](#5-open-questions--things-to-complete)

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

## 3. Peak-area QC

One QC decision was made on top of the pipeline output, and it is the one that
matters for interpreting §4.

**Manual peak-shape QC.** A small number of low-intensity "peaks" reported by the
automated feature finder for the degradation products, in untreated samples, were
manually inspected in El-MAVEN and found to be non-Gaussian (single-scan,
triangular / spike-shaped) and absent from both blank controls (LB-only,
solvent-only) — consistent with picking artifacts rather than real detections.
These were excluded and treated as not detected.

This is the answer to the obvious objection against §4: that the putative linear
surfactin and the degradation products are LC–MS artifacts rather than real
species. The exclusion was performed in El-MAVEN before export, so the exported
CSV already carries those cells as zero.

The wording carried into the thesis Methods is:

> Peaks lacking a characteristic chromatographic elution profile were manually
> excluded and considered not detected.

**No normalization was applied.** An earlier version of this post described a
background/TIC normalization step. That step was never used: it does not appear in
the thesis Methods and it is not in the script that produced the figure. It has
been removed from this post to stop it being mistaken for what was done.

---

## 4. Surfactin depletion and degradation-product formation

Intact surfactin C15, the putative linear intermediate (C15), and the two
degradation products (lipopeptidic C15, peptidic), in the biomass fraction, with
and without surfactin, at 2, 12 and 20 h. A 2×2 figure, one panel per compound.

**Raw El-MAVEN peak areas are plotted as measured.** No normalization of any kind:
no background or TIC scaling, no per-time-point centring, no internal standard.
That is defensible here because all samples were injected at the same volume, and
within each time point the treated and untreated cultures were extracted and run
together. The question being asked is how much compound is present in the
environment, not how much per cell, so no OD or CFU normalization is applied
either.

Three things the figure deliberately does **not** support:

- **Comparison between panels.** Different compounds ionize with different
  efficiency, so marker heights are not on a common scale. Only the shape of each
  compound's own trajectory over time can be read.
- **Per-cell interpretation.** Signal is per fixed extraction/injection volume.
- **Replicate-to-replicate extraction efficiency.** Correcting for that would need
  a spiked internal standard, which was not used.

Error bars are the **sample standard deviation (SD)** of the five biological
replicates, not the SEM. Every individual replicate is drawn as an open circle on
top of the mean, so the spread and the n are visible rather than inferred. The
y-axis is linear, not log.

> **Which script this is.** An earlier version of this post carried a different
> script (`surfactin_degradation.py`) that normalized to a feature background,
> plotted SEM on a log axis, and covered only three compounds. That script did not
> produce the thesis figure and contradicted the thesis Methods. It has been
> replaced by the one below.

Input: `C15 lipo-pep-intact-linear el maven intensity values.csv`, an El-MAVEN
targeted-extraction export. **This file is not yet in the repository** — see §5.

```python
"""
surfactin_timecourse_biomass.py

Intact surfactin C15, the putative linear intermediate (C15) and the two
degradation products (lipopeptidic C15, peptidic) in the BIOMASS fraction,
with and without surfactin, at 2, 12 and 20 h.

WHAT THIS DOES, AND DELIBERATELY DOES NOT DO
--------------------------------------------
- Raw El-MAVEN peak areas are plotted AS MEASURED. No normalisation of any
  kind is applied: no background/TIC scaling, no per-time-point centring, no
  internal standard. All samples were injected at the same volume, and within
  each time point treated and untreated cultures were extracted and run
  together.
- Error bars are the SAMPLE STANDARD DEVIATION (SD) of the five biological
  replicates, not the SEM.
- Every individual replicate is drawn as an open circle on top of the mean, so
  the reader sees the spread and the n directly rather than inferring it.
- Panels are NOT on a common y-scale and the y-axis is linear, not log.
  Different compounds ionise with different efficiency, so bar or marker
  heights must not be compared between panels - only the shape of each
  compound's own trajectory over time.
- Signal is reported per fixed extraction/injection volume, NOT per cell. The
  question is how much compound is present, not how much per cell, so no
  OD/CFU normalisation is applied.

INPUT
-----
One El-MAVEN targeted-extraction CSV with a "compound" column and one column
per sample, named like:

    biomass_20h_+srf_e_G-E5_1_6437
    |       |    |    |
    |       |    |    replicate (a-e)
    |       |    condition (+srf / -srf)
    |       time point
    fraction

The file may carry extra summary rows appended below the data; only the rows
whose "compound" value appears in COMPOUNDS is read, so those are ignored.
The file is read as latin-1 because the El-MAVEN export is not valid UTF-8.

OUTPUT
------
A 2x2 figure (PNG + PDF) and a tidy CSV of the plotted means, SDs and n.
"""

import csv
import re
import statistics as stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

# =============================================================================
# SETTINGS
# =============================================================================

INPUT_CSV = "C15 lipo-pep-intact-linear el maven intensity values.csv"
OUTPUT_PNG = "surfactin_timecourse_biomass.png"
OUTPUT_PDF = "surfactin_timecourse_biomass.pdf"
OUTPUT_CSV = "surfactin_timecourse_biomass_summary.csv"

FRACTION = "biomass"

# Panel order (A, B, C, D) -> exact "compound" value in the CSV : panel title
COMPOUNDS = {
    "Surfactin C15":        "Surfactin C15",
    "Surfactin C15 linear": "Putative Linear Surfactin C15",
    "Lipopetidic C15":      "Lipopeptidic Degradation Product (C15)",
    "Peptidic":             "Peptidic Degradation Product",
}

TIMEPOINTS = ["2", "12", "20"]
CONDITIONS = ["+srf", "-srf"]
CONDITION_LABELS = {
    "+srf": "Surfactin treated samples",
    "-srf": "Untreated samples",
}
CONDITION_COLORS = {
    "+srf": "#F3C13A",   # yellow
    "-srf": "#1E4E5F",   # dark teal
}

Y_SCALE = 1e3                              # plot in thousands
Y_LABEL = "Peak area (X 10$^3$ a.u)"
X_LABEL = "Time (hr)"

SHOW_REPLICATE_POINTS = True
POINT_SIZE = 18
POINT_EDGE_WIDTH = 0.8
POINT_COLOR = "#555555"

MARKER_SIZE = 5
LINE_WIDTH = 1.6
ERRORBAR_CAPSIZE = 3
ERRORBAR_WIDTH = 1.2

FIGSIZE = (7.2, 6.2)
PANEL_LETTERS = ["A", "B", "C", "D"]
TITLE_SIZE = 9
LABEL_SIZE = 9
TICK_SIZE = 8
LETTER_SIZE = 13
DPI = 300

# =============================================================================
# PARSING
# =============================================================================

SAMPLE_PATTERN = re.compile(
    r"^(?P<fraction>\w+?)_(?P<timepoint>\d+)h_(?P<condition>[+-]srf)_(?P<replicate>[a-z])_"
)


def parse_sample_name(name):
    """Return (fraction, timepoint, condition, replicate), or four Nones for a
    column that is not a biological sample (controls, metadata columns)."""
    m = SAMPLE_PATTERN.match(name)
    if not m:
        return None, None, None, None
    return (m.group("fraction"), m.group("timepoint"),
            m.group("condition"), m.group("replicate"))


def load_values(path, fraction, compounds):
    """{compound: {(timepoint, condition): [replicate values]}}

    Values are taken exactly as exported. A missing peak is a 0 in the El-MAVEN
    output and is kept as 0 -- it is a genuine non-detection, not missing data,
    and on a linear axis it plots correctly at the origin.
    """
    with open(path, encoding="latin-1", newline="") as fh:
        rows = list(csv.reader(fh))

    header = rows[0]
    compound_col = header.index("compound")

    sample_cols = []
    for idx, col in enumerate(header):
        frac, tp, cond, rep = parse_sample_name(col)
        if frac == fraction and tp in TIMEPOINTS and cond in CONDITIONS:
            sample_cols.append((idx, tp, cond, rep))

    data = {c: {(tp, cond): [] for tp in TIMEPOINTS for cond in CONDITIONS}
            for c in compounds}

    for row in rows[1:]:
        if len(row) <= compound_col:
            continue
        name = row[compound_col].strip()
        if name not in compounds:          # skips appended summary rows
            continue
        for idx, tp, cond, _rep in sample_cols:
            raw = row[idx].strip().replace(",", "")
            data[name][(tp, cond)].append(float(raw) if raw else 0.0)

    for name, groups in data.items():
        for key, vals in groups.items():
            if not vals:
                raise ValueError(f"No {fraction} samples found for {name!r} at {key}.")
    return data


def summarize(values):
    """mean, SD and n. SD of a single value is 0 by convention here."""
    n = len(values)
    mean = stats.mean(values)
    sd = stats.stdev(values) if n > 1 else 0.0
    return mean, sd, n


# =============================================================================
# PLOTTING
# =============================================================================

def draw_panel(ax, compound, title, data):
    x = list(range(len(TIMEPOINTS)))

    for cond in CONDITIONS:
        means, sds = [], []
        for tp in TIMEPOINTS:
            mean, sd, _ = summarize(data[compound][(tp, cond)])
            means.append(mean / Y_SCALE)
            sds.append(sd / Y_SCALE)

        ax.errorbar(
            x, means, yerr=sds,
            marker="o", markersize=MARKER_SIZE,
            linewidth=LINE_WIDTH, elinewidth=ERRORBAR_WIDTH,
            capsize=ERRORBAR_CAPSIZE, capthick=ERRORBAR_WIDTH,
            color=CONDITION_COLORS[cond], ecolor=CONDITION_COLORS[cond],
            zorder=3,
        )

        if SHOW_REPLICATE_POINTS:
            for xi, tp in zip(x, TIMEPOINTS):
                vals = [v / Y_SCALE for v in data[compound][(tp, cond)]]
                ax.scatter(
                    [xi] * len(vals), vals,
                    s=POINT_SIZE, facecolors="none",
                    edgecolors=POINT_COLOR, linewidths=POINT_EDGE_WIDTH,
                    zorder=4,
                )

    ax.set_xticks(x)
    ax.set_xticklabels(TIMEPOINTS)
    ax.set_xlim(-0.35, len(TIMEPOINTS) - 0.65)
    ax.set_ylim(bottom=0)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=4))

    ax.set_title(title, fontsize=TITLE_SIZE)
    ax.set_xlabel(X_LABEL, fontsize=LABEL_SIZE)
    ax.set_ylabel(Y_LABEL, fontsize=LABEL_SIZE)
    ax.tick_params(labelsize=TICK_SIZE)

    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_color("#BBBBBB")
        ax.spines[side].set_linewidth(0.8)


def build_figure(data):
    fig, axes = plt.subplots(2, 2, figsize=FIGSIZE)
    flat = axes.flatten()

    for ax, letter, (compound, title) in zip(flat, PANEL_LETTERS, COMPOUNDS.items()):
        draw_panel(ax, compound, title, data)
        ax.text(-0.22, 1.08, letter, transform=ax.transAxes,
                fontsize=LETTER_SIZE, fontweight="bold", va="top", ha="left")

    handles = [Patch(facecolor=CONDITION_COLORS[c], edgecolor="none",
                     label=CONDITION_LABELS[c]) for c in CONDITIONS]
    fig.legend(handles=handles, loc="lower center", ncol=2,
               frameon=False, fontsize=LABEL_SIZE,
               bbox_to_anchor=(0.5, 0.0), handlelength=1.6, handleheight=1.1)

    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.subplots_adjust(hspace=0.42, wspace=0.34)
    return fig


def write_summary(data, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["compound", "fraction", "timepoint_h", "condition",
                    "mean_peak_area", "sd_peak_area", "n", "replicate_values"])
        for compound in COMPOUNDS:
            for tp in TIMEPOINTS:
                for cond in CONDITIONS:
                    vals = data[compound][(tp, cond)]
                    mean, sd, n = summarize(vals)
                    w.writerow([compound, FRACTION, tp, cond,
                                round(mean, 1), round(sd, 1), n,
                                ";".join(str(round(v, 1)) for v in vals)])


def main():
    data = load_values(INPUT_CSV, FRACTION, set(COMPOUNDS))

    for compound in COMPOUNDS:
        print(f"\n--- {compound} ({FRACTION}) ---")
        for cond in CONDITIONS:
            for tp in TIMEPOINTS:
                mean, sd, n = summarize(data[compound][(tp, cond)])
                print(f"  {tp:>2} h  {cond:<5}  mean {mean:12,.1f}   SD {sd:10,.1f}   n={n}")

    fig = build_figure(data)
    fig.savefig(OUTPUT_PNG, dpi=DPI, bbox_inches="tight")
    fig.savefig(OUTPUT_PDF, bbox_inches="tight")
    write_summary(data, OUTPUT_CSV)
    print(f"\nSaved {OUTPUT_PNG}, {OUTPUT_PDF} and {OUTPUT_CSV}")


if __name__ == "__main__":
    main()
```

---

## 5. Open questions / things to complete

- [ ] Deposit `C15 lipo-pep-intact-linear el maven intensity values.csv`, the input
      to the script in §4
- [ ] Media fraction analysis (currently archived at -80°C, not processed)
- [ ] Instrument / LC method details (column, gradient, ionization mode)
- [ ] MZmine parameter file / version
- [ ] SIRIUS version + settings
- [ ] GNPS job link(s) / network parameters
- [ ] MetaboCano settings and exact significance thresholds used
- [ ] Confirm chain-length summation vs. C15-only decision for surfactin
      quantification (currently C15-only, see §4)
- [ ] Add the exported figures to the repository and link them from §4
