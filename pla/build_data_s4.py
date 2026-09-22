"""Assemble Data S4 (immunofluorescence colocalization): a contents index + two flat sheets.

  S4-1 IF per-cell measurements  one row per cell: donor, condition, antibody pair, cell area,
                                 vesicle counts/sizes/intensities, both split colocalization
                                 coefficients in both directions.
  S4-2 IF colocalization stats   per coloc direction: donor means, mean +/- SEM, paired t-test.

Source data for the n=6 superplots. Loading, donor numbering and the statistics are the ones
`coloc_analysis.py` draws the figures with -- nothing is re-derived here -- so the donor means
and P values on S4-2 are the numbers on the panels. The vesicle abundance/size superplots are
not in the manuscript, so they get no stats sheet; their per-cell values stay on S4-1.

No donor is chromatic-aberration corrected: D1-D3 come from the 20260729 export and D4-D6
from the original 20260908 export, not the 20260910 re-export that corrected their Fy2
channel (`coloc_analysis.UNCORRECTED_DATA_ROOTS`). That export lacks the cell area, which is
joined from the re-export of the same cells -- the correction leaves cell masks untouched
(see `coloc_analysis.backfill_cell_size`). These are the numbers in
`08_IF/plots_n6_15filter_noCAcorrection`.

    conda run -n macrophage-2026 python pla/build_data_s4.py
"""

import re
import sys
from pathlib import Path

import pandas as pd

# make `import src.*` work when run from anywhere in the repo, and `coloc_analysis`, which
# imports `pla_plotting` as a top-level module
REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import coloc_analysis as ca  # noqa: E402
from pla_plotting import grand_summary, paired_ttest, summarize_donors  # noqa: E402
from src.supp_data import SuppSheet, write_supplementary_workbook  # noqa: E402

OUTPUT_XLSX = REPO_ROOT / "Data S4.xlsx"

# The figures summarize each donor by its mean (see `--agg` in coloc_analysis.py).
AGG = "mean"

# The assay names the stimulus LPS; the shipped sheets say TLR4, as Data S1-S3 do. Statistics
# are computed on the assay labels (`paired_ttest` looks for "LPS") and renamed on the way out.
STIMULUS = "TLR4"
CONDITION_LABELS = {"M0": "M0", "LPS": STIMULUS}

# Every pair is Fy2 against one other marker.
REFERENCE_MARKER = "Fy2"
GENERIC_MARKER = "marker"

# The exporter's own typos, spelled out in the shipped headers.
HEADER_FIXES = [
    (re.compile(r"\)Thesh="), ") Thresh="),
    (re.compile(r"by InegrIntense"), "by integrated intensity"),
]

# Only D4-D6 carries these, and they are not comparable across deliveries: D1-D3's "volume"
# is the masked area times a fixed cell height, D4-D6's the masked area itself (see
# coloc_analysis.CELL_SIZE_COL).
DROPPED_MEASUREMENTS = ["Mean: Volume[Total] : Cells3D", "Mean: Volume[Total] : Nuclei3D"]

# Columns `load_pair` adds or that carry layout-dependent metadata, re-expressed in the lead.
NON_MEASUREMENT_COLS = set(ca.META_COLS) | {"SourceID", "Batch", "Donor", "Condition"}

CELL_ID_RE = re.compile(r"(cel_[0-9a-f-]+)", re.IGNORECASE)

PERCELL_LEAD = [
    "Antibody pair",
    "Marker",
    "Condition",
    "Donor",
    "Donor source ID",
    "Image file",
    "Cell ID",
]
FREEZE_COLS = 4

RELATED = "(related to Figure 4 and Extended Data Fig. 6)"
STATS_SENTENCE = (
    "Per-cell values were averaged per donor and condition, and bars show the mean ± SEM of "
    "donor means; P values are from a two-sided paired t-test across n = 6 donors."
)

PERCELL_SHEET_NAME = "S4-1 IF per-cell measurements"
PERCELL_TITLE = (
    "Per-cell immunofluorescence measurements of Fy2 with Fy1, Fy4 and Rab5 in M0 and TLR4 "
    f"stimulated macrophages {RELATED}"
)
PERCELL_DESCRIPTION = (
    "Per-cell vesicle counts, sizes and intensities and split colocalization coefficients of "
    "Fy2 with Fy1, Fy4 or Rab5 (marker) in M0 and TLR4 stimulated macrophages. Coefficients "
    "are shown in both directions: Coloc. (X/Y) is the fraction of the X signal on Y. "
    f"Puncta with a radius < 0.15 µm were excluded. Data are from n = 6 donors."
)

COLOC_SHEET_NAME = "S4-2 IF colocalization stats"
COLOC_TITLE = (
    "Donor-level colocalization of Fy2 with Fy1, Fy4 and Rab5 in M0 and TLR4 stimulated "
    f"macrophages {RELATED}"
)
COLOC_DESCRIPTION = (
    "Split colocalization coefficients for each direction of each antibody pair. "
    f"{STATS_SENTENCE}"
)


def generic_header(col, marker):
    """The shipped name of a per-cell column: the pair's marker named `marker`, typos fixed."""
    col = re.sub(rf"\b{re.escape(marker)}\b", GENERIC_MARKER, col)
    for pattern, replacement in HEADER_FIXES:
        col = pattern.sub(replacement, col)
    return col


def pair_label(marker):
    return f"{marker}-{REFERENCE_MARKER}"


def load_pairs():
    """{pair: per-cell frame} for the uncorrected n=6 run, donors numbered D1-D6 as on the
    figures."""
    pairs = ca.discover_pairs(ca.UNCORRECTED_DATA_ROOTS)
    cell_size_pairs = ca.discover_pairs([ca.UNCORRECTED_CELL_SIZE_ROOT])
    loaded = {pair: ca.load_pair(cells, cell_size_pairs.get(pair))
              for pair, cells in sorted(pairs.items())}
    donor_labels = ca.assign_donor_labels(loaded.values())
    for data in loaded.values():
        data["Donor"] = data["Donor"].map(donor_labels)
    return loaded


def build_percell(loaded):
    """S4-1: every cell of every pair on one sheet, under marker-generic headers."""
    frames, measurement_cols = [], None
    for pair, data in loaded.items():
        marker = ca.primary_marker(data)
        data = data.assign(
            **{ca.normalized_count_col(marker):
               data[f"Numb. Ves. ({marker})"] / data[ca.CELL_SIZE_COL]}
        )
        measurements = [
            c for c in data.columns
            if c not in NON_MEASUREMENT_COLS
            and c not in DROPPED_MEASUREMENTS
        ]
        renamed = {c: generic_header(c, marker) for c in measurements}
        cols = list(renamed.values())
        if measurement_cols is None:
            measurement_cols = cols
        assert set(cols) == set(measurement_cols), (
            f"{pair}: measurement columns differ from the first pair's: "
            f"{sorted(set(cols) ^ set(measurement_cols))}"
        )

        cell_id = data["FullName"].astype(str).str.extract(CELL_ID_RE, expand=False)
        assert cell_id.notna().all(), f"{pair}: FullName without a cel_ id"
        lead = pd.DataFrame({
            "Antibody pair": pair_label(marker),
            "Marker": marker,
            "Condition": data["Condition"].astype(str).map(CONDITION_LABELS),
            "Donor": data["Donor"],
            "Donor source ID": data["SourceID"],
            "Image file": data["FileName"].astype(str).str.strip(),
            "Cell ID": cell_id,
        })
        frame = pd.concat([lead, data[measurements].rename(columns=renamed)], axis=1)
        # Condition order (M0 first) rides on the categorical; donor, then delivered order.
        frame["_cond"] = data["Condition"].cat.codes
        frames.append(frame.sort_values(["_cond", "Donor"], kind="stable").drop(columns="_cond"))

    percell = pd.concat(frames, ignore_index=True)[PERCELL_LEAD + measurement_cols]

    assert not percell["Cell ID"].duplicated().any(), "duplicate Cell IDs"
    expected = sum(len(d) for d in loaded.values())
    assert len(percell) == expected, f"{len(percell)} rows, loaded {expected} cells"
    return percell


def donor_stats(data, col):
    """Donor means, mean +/- SEM, cell counts and paired test for one per-cell column.

    `coloc_analysis.superplot` without the drawing: NaN cells dropped, cells collapsed to one
    mean per donor x condition, then the grand summary and the paired t-test on those means.
    """
    sub = data[data[col].notna()]
    donor_values = summarize_donors(sub, col, AGG)
    grand = grand_summary(donor_values).set_index("Condition")
    tstat, pval, n_donors = paired_ttest(donor_values)

    row = {}
    values = donor_values.set_index(["Donor", "Condition"])["donor_value"]
    for donor in sorted(data["Donor"].unique()):
        for cond in ca.CONDITIONS:
            row[f"{donor} {CONDITION_LABELS[cond]} mean"] = values.get((donor, cond))
    for cond in ca.CONDITIONS:
        row[f"{CONDITION_LABELS[cond]} mean"] = grand.loc[cond, "mean"]
        row[f"{CONDITION_LABELS[cond]} SEM"] = grand.loc[cond, "sem"]
    row["n donors"] = n_donors
    for cond in ca.CONDITIONS:
        row[f"n cells {CONDITION_LABELS[cond]}"] = int((sub["Condition"] == cond).sum())
    row["t statistic"] = tstat
    row["P (paired t-test)"] = pval
    return row


def build_coloc_stats(loaded):
    """S4-2: one row per direction, intensity-weighted coefficient."""
    rows = []
    for data in loaded.values():
        marker = ca.primary_marker(data)
        for col, X, Y in ca.coloc_columns(data, "intensity"):
            rows.append({
                "Antibody pair": pair_label(marker),
                "Direction": f"{X}/{Y}",
                "Numerator": X,
                "Denominator": Y,
                "Per-cell column (S4-1)": generic_header(col, marker),
                **donor_stats(data, col),
            })
    return pd.DataFrame(rows)


def main():
    loaded = load_pairs()
    sheets = [
        SuppSheet(1, PERCELL_SHEET_NAME, PERCELL_TITLE, PERCELL_DESCRIPTION,
                  build_percell(loaded)),
        SuppSheet(2, COLOC_SHEET_NAME, COLOC_TITLE, COLOC_DESCRIPTION,
                  build_coloc_stats(loaded)),
    ]
    stats = sheets[1]
    assert (stats.df["n donors"] == 6).all(), f"{stats.sheet_name}: not every row is n=6"

    write_supplementary_workbook(OUTPUT_XLSX, sheets, freeze_cols=FREEZE_COLS)
    print(f"Wrote {OUTPUT_XLSX}")
    for s in sheets:
        print(f"  '{s.sheet_name}': {s.df.shape[0]} rows x {s.df.shape[1]} columns")


if __name__ == "__main__":
    main()
