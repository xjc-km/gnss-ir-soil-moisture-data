# GNSS-IR Soil Moisture Supplementary Data

**Related manuscript:** *Evaluating Dual-Frequency Phase Weighting for GPS–GLONASS Soil Moisture Retrieval Using Matched Satellite Arcs*

We share the processed data and analysis code for our supplementary GNSS interferometric reflectometry (GNSS-IR) experiments at P031 and P033. The workbook contains the daily estimates, summary statistics, and figure source data. The archived arc phases and run configurations support reanalysis of the S7 and S8 retrievals.

## Study design and coverage

Our main analysis spans 1 August–30 September 2017 (61 calendar days). We calibrated the models on 2–31 August and applied the August settings to the September holdout. We also evaluated three five-day forward test blocks in August and tested the effect of adding GLONASS satellites at P031 in September and October.

| Analysis | P031 | P033 |
|---|---|---|
| Matched-arc calibration, 2–31 August | 18 usable days of 30 | 30 usable days of 30 |
| Pooled August forward tests | 9 scoring days of 15 | 15 scoring days of 15 |
| September holdout, seven satellites | 14 predictions and 14 scoring days of 30 | 30 predictions and 27 scoring days of 30 |

At P031, our main configuration used GPS G01, G03, G11, G12, G13 and G28, and GLONASS R24. At P033, it used GPS G05, G12, G18, G25, G27 and G29, and GLONASS R20. At P031, adding R21 and R22 increased September scoring days from 14 to 28. In October, the seven- and nine-satellite configurations had 15 and 27 scoring days, respectively, with 15 dates in common.

S7 uses equal L1 and L2 weights within each satellite. S8 uses entropy weights derived from training data. Within each configuration, both schemes share the same accepted arcs and inter-satellite coefficients. We fitted linear regression (LR), radial basis function regression (RBF), and random forest (RF) models.

## Reference data and scoring

We used GPS and GLONASS observations from the Plate Boundary Observatory station archives and daily near-surface volumetric water content (VWC) from PBO H2O Release 2.5. We matched the reference records, timestamped at 12:00 UTC, to the corresponding observation dates. The reference is missing at P033 on 15, 23 and 24 September and at P031 on 30 and 31 October. We retained blank values and scored dates with both an estimate and a reference. We use shared scoring dates for paired comparisons.

The PBO H2O product and our GPS L2C benchmark both use reflected GPS L2C signals. We interpret the scores as measures of agreement with PBO H2O. See the [PBO H2O citation guidance](https://www.unavco.org/data/gps-gnss/derived-products/pbo-h2o/documentation/citation.html).

VWC, residuals, bias and RMSE are in cm³/cm³. Phase values are in radians and reflector heights are in metres. Residuals equal the estimate minus the reference, and bias is the mean residual. The paired ΔRMSE is RMSE(S8) minus RMSE(S7). The field `r` is Pearson correlation and is blank when undefined. DOY is day of year in 2017.

## Files

| File | Contents |
|---|---|
| [results.xlsx](data/results.xlsx) | 36 worksheets with figure source data, daily estimates, reference values, residuals, coverage, evaluation metrics, track parameters, frequency weights and model settings. The first worksheet maps panels to source columns and filters. |
| [arc_phases_aug_sep.csv.gz](data/arc_phases_aug_sep.csv.gz) | Selected-track L1/L2 phase anomalies for both stations and the August and September analysis splits. |
| [arc_phases_oct_p031.csv.gz](data/arc_phases_oct_p031.csv.gz) | Selected-track L1/L2 phase anomalies at P031 for the October evaluation, including its August calibration arcs. |
| [reference_vwc.csv](data/reference_vwc.csv) | Daily PBO H2O VWC used by the replay, keyed by station and UTC date. |
| [august_september_run.json](data/august_september_run.json), [october_run.json](data/october_run.json) | Satellite sets, calibration and evaluation windows, and fitted model settings. |
| [arc_phase.py](code/arc_phase.py), [fusion_models.py](code/fusion_models.py) | Original arc identification, spectral and fixed-height phase quality control, entropy weighting, satellite fusion and regression code. |
| [replay_fusion.py](code/replay_fusion.py), [redraw_figures.py](code/redraw_figures.py) | Entry points for replaying the fusion analyses and redrawing the figures. |

In the phase archives, `training_track_qc` indicates whether a row passed the fixed-height and phase checks. The replay uses rows marked `ok` and averages phase by satellite, frequency and day. The workbook holds the GPS L2C benchmark outputs and historical comparison results alongside the fusion analyses.

## Run the analysis

We tested these commands with Python 3.10 and the versions in `requirements.txt`. From the repository root, run:

~~~sh
python -m pip install -r requirements.txt
python code/replay_fusion.py
python code/redraw_figures.py --workbook data/results.xlsx --output outputs/figures
~~~

The replay starts from processed arc phases and uses the archived satellite selections. It re-estimates fusion weights and fits the models on each calibration window. It writes daily predictions and split-level metrics to `outputs/fusion_replay/`. The figure script writes six groups of PNGs and PDFs to `outputs/figures/`. Append `--svg` to export SVG files as well.

For the original preparation workflow, `arc_phase.py` reads epoch-level SNR data and produces the spectral arrays used by `fusion_models.py`. Those inputs come from the raw observation processing workflow. The commands above use the archived arc phases and reported benchmark outputs to reproduce the fusion analyses and figures included here.
