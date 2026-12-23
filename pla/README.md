# PLA and colocalization analysis

Proximity ligation assay (PLA) and immunofluorescence colocalization of Fy2 with Fy1, Fy4 and Rab5
in M0 and LPS-stimulated macrophages.

## Statistics

All comparisons use superplots (Lord et al., 2020). Per-cell values were collapsed to one value
per donor and condition (mean, or median as a sensitivity check). P-values were calculated with a
paired t-test across donors, never across cells. Bars show the mean ± SEM of donor values.

## PLA

The per-cell PLA particle count (Ch1) was compared between M0 and LPS. As a robustness check, the
test was repeated without the two date-named samples (20260513, 20260616).

## Colocalization

Six donors were pooled from two image deliveries (D1–D3, D4–D6). Objects smaller than 0.15 µm were
excluded. The split
colocalization coefficient was used: intensity-weighted, threshold 0.25, random overlap subtracted.
Both directions were analyzed for each pair: Coloc(X/Y) is the fraction of X signal on Y. Values
were also shown as a percentage of each donor's M0 value, annotated with the raw-value p-value.
Vesicle count, count per unit cell area, and mean vesicle size were compared the same way.

## Data S4

`build_data_s4.py` writes `Data S4.xlsx` at the repo root. It has two sheets: per-cell
measurements for all six donors (including the vesicle counts and sizes) and donor-level
colocalization statistics. The vesicle superplots are not in the manuscript, so they have no
statistics sheet. It uses the same loading and statistics as `coloc_analysis.py`.

    conda run -n macrophage-2026 python pla/build_data_s4.py

D4–D6 are read from the 20260908 export, and their cell area is joined from the 20260910 re-export
of the same cells. These match `08_IF/plots_n6_15filter_noCAcorrection`.
