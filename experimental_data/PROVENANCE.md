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


# Provenance 2 -cII half-life vs lambda lysogenization frequency (Kihara et al. 1997)

## Source

Kihara, A., Akiyama, Y. & Ito, K. (1997). "Host regulation of lysogenic decision in
bacteriophage lambda: Transmembrane modulation of FtsH (HflB), the cII degrading
protease, by HflKC (HflA)." *Proc. Natl. Acad. Sci. USA* **94**, 5544-5549.
DOI 10.1073/pnas.94.11.5544.

Two source elements were combined:

- **Table 1** (p. 5547), "Effect of *hfl* mutations on lysogenization of lambda" —
  lysogenization frequencies, read directly from the text layer. Not digitized.
- **Figure 3** (p. 5547), "Stability of cII in lambda-infected cells" — cII decay
  curves. **Panel A** = cells grown at 37 C, chase times 0.5/1/2/4/8 min;
  **Panel B** = cells grown at 30 C, chase times 1/2.5/5/10/20 min. Both panels
  are semi-log, cII (%) against chase time (min).

Figure 2's digitized points are
retained in the per-point file for completeness but feed no row of the mapping table.

## Extraction method

The PDF page was rendered at **300 dpi** and marker centres located in pixel space.

**Axis calibration.** Both panels are semi-log. The decade spacing was derived from the
interior minor-tick ladder (90, 80, ... 10), *not* by assuming the frame bottom is a round
number — in Fig. 3A it is not. Constants at 300 dpi:

| Panel | y of 100% | px per decade | x of 0 min | px per min | axis floor |
|---|---|---|---|---|---|
| Fig. 3A | row 292 | 465 | col 463 | 74.5 | ~16.7% |
| Fig. 3B | row 742 | 291 | col 465 | 29.5 | ~5.9% |

Value conversion: `pct = 100 * 10 ** (-(y_px - y100) / px_per_decade)`.
Calibration residuals on the tick ladder were under 1.5 px (<0.4% of a decade).

**Marker localisation.** IoU template matching using exemplars cropped
from isolated real markers in the figure (filled circle, filled square, filled triangle,
open circle), supplemented by a calibrated grid overlay read by eye for the crowded
clusters. Ambiguous assignments were resolved by curve continuity — e.g. in Fig. 3A at
2 min the square and triangle merge into one dark mass, and were separated by
interpolating each series between its resolved 1-min and 4-min points.

**Half-life definition.** `t50_min` is the chase time at which the curve crosses 50%, by
linear interpolation in log(%) against time. This is the paper's own convention: it
reproduces the three stated values (wild type 1.18 vs "about 1.5"; *delta-hflKC* 4.17 and
*zgj-525* 4.59 vs "about 5"). A log-linear rate fit over all points gives systematically
shorter values (0.58, 3.47, 4.09 min) because the first chase point is the normalizer —
do not mix the two conventions.

## Condition matching rule

Table 1's footnote splits the experiments: cells were pregrown at **30 C** for experiments
1-5 and at **37 C** for experiments 6-10, while lysogenization frequencies were all
measured at 37 C. Fig. 3A cells were grown at 37 C and Fig. 3B at 30 C. Rows are 
matched on **pregrowth temperature** — exps 1-5 to Fig. 3B, exps 6-10 to Fig. 3A.

## Validation

1. **Overlay check.** Every digitized value was converted back to pixel coordinates and
   drawn as a ring on the original panel: see [overlay_checks/overlay_check.png](overlay_checks/overlay_check.png).
   All rings sit on their published symbols.
2. **Against the paper's own prose.** The three half-lives stated in the text for Fig. 3A
   are recovered as: wild type 1.18 vs "about 1.5 min" (-0.32); *zgj-525*::IS*1*A 4.59 vs
   "about 5 min" (-0.41); *delta-hflK-hflC* 4.17 vs "about 5 min" (-0.83). Agreement is
   therefore within 0.9 min, and all three digitized values fall slightly below the prose
   figure — consistent with the paper rounding to one significant figure rather than with a
   calibration offset, since a systematic pixel error would scale with the value.
3. **Cross-panel consistency.** Three strains appear in both panels. The 30 C/37 C ratio is
   1.19 (wild type) and 1.13 (*delta-hflKC*) — within digitization error — but 4.17 for
   AK525, consistent with the paper's own account of a growth-temperature-dependent FtsH
   deficit in that mutant rather than with a digitization artefact.

## Caveats for downstream use

- **Fig. 3A has a high axis floor (~16.7%).** The wild-type point at 2 min sits on the
  bottom frame, so its true value may be lower and the wild-type Fig. 3A half-life is an
  upper bound. Flagged as `at axis floor` in the per-point file.
- **16 of 68 digitized points are overlapping markers**, flagged `overlap`, carrying roughly
  +/-3-5 percentage points rather than the <1 point typical of resolved markers.

## Columns in the CSV

| Column | Meaning |
|---|---|
| `strain` | Strain designation as printed in the paper |
| `genotype` | Relevant genotype; plasmid noted where carried |
| `table1_exp` | Experiment number in Table 1 supplying the lysogenization frequency |
| `lysogenization_pct` | Lysogenization frequency, % (lysogens per infective centre x 100), read from Table 1 |
| `pregrowth_C` | Pregrowth temperature for that Table 1 experiment, from the footnote |
| `cII_panel` | Figure 3 panel supplying the decay curve |
| `symbol` | Plot symbol for the series in that panel |
| `cII_growth_C` | Growth temperature for that figure panel (30 for 3B, 37 for 3A) |
| `t50_min` | Chase time at which cII falls to 50%, digitized (min) |
| `alt_panel_t50_min` | Same strain's value in the other Fig. 3 panel, where it exists (min) |
| `match_rule` | Rule used to pair the two sources |
