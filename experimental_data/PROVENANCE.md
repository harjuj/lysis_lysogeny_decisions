# Provenance 1 — digitized lysogeny data, Zeng et al. 2010 Figure 2C

**Data file:** [zeng2010_fig2c_lysogeny.csv](zeng2010_fig2c_lysogeny.csv)

**Overlay check:** [overlay_checks/fig2c_extraction_check.png](overlay_checks/fig2c_extraction_check.png)

## Source

Zeng L, Skinner SO, Zong C, Sippy J, Feiss M, Golding I.
*Decision Making at a Subcellular Level Determines the Outcome of Bacteriophage Infection.*
Cell 141:682–691 (2010). DOI 10.1016/j.cell.2010.03.034

No tabulated source data exists, so the panel was digitized: 
**Figure 2C** — percentage of cells undergoing lysogeny vs.
multiplicity of infection, three series (all cells, n=1706; short cells,
length < population median, n=827; long cells, length >= population median, n=879).
Working copy was the supplemental PDF `mmc3.pdf`, which contains the full article
text, the supplemental experimental procedures and Figures S1–S3.

## Method

1. Page 4 of `mmc3.pdf` rendered at 400 dpi (pypdfium2).
2. Axes calibrated from automatically detected tick marks: y-axis ticks at
   0/20/40/60/80/100 % (8.375 px per percentage point, axis limits -10 to 110 %);
   x-axis ticks at MOI 0–5 (264.1 px per MOI unit).
3. Markers isolated by RGB colour masks (one per series), then binary erosion with
   a 9x9 structuring element to remove the fitted curves and error-bar strokes,
   which are drawn in the same colour but are thin. Surviving cores are the filled
   squares; centroids converted to data coordinates.
4. SEM read from the error-bar cap positions. Caps occluded by a crossing fit
   curve were recovered from the opposite cap (all bars are symmetric).

## Validation

- Recovered marker x-positions fall on exact integers plus the panel's cosmetic
  series jitter (+0.00 all cells, +0.05 short, +0.10 long) — confirms the x calibration.
- All-cells MOI=1: extracted 34.0 %. The article text gives 71/213 polar and
  37/100 nonpolar lysogens = 108/313 = 34.5 %.
- Residuals against the paper's own published Hill fits (h=1.00/K=1.80 all cells;
  h=1.00/K=1.15 short; h=1.20/K=2.70 long) are within +/-5 percentage points except
  the MOI=4 points, which genuinely sit below their fitted curves in the original
  (all cells -4.3, long cells -8.3).

Estimated digitization error: well under 1 percentage point, i.e. negligible
relative to the plotted SEMs (1.9–16.5 points).

## Columns in the CSV

| column | meaning |
|---|---|
| `series` | All cells / Short cells / Long cells |
| `MOI` | single-cell multiplicity of infection (1–5) |
| `pct_lysogeny` | digitized marker value, % |
| `sem_pct` | digitized error-bar half-length, percentage points (SEM) |
| `hill_fit_pct` | value of the paper's published Hill fit at that MOI, % |
| `resid` | `pct_lysogeny` - `hill_fit_pct` |
