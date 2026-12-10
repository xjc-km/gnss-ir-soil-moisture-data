# GNSS-IR Soil Moisture Supplementary Data

**Related manuscript:** *Evaluating Dual-Frequency Phase Weighting for GPS–GLONASS Soil Moisture Retrieval Using Matched Satellite Arcs*

We document the datasets, analysis outputs, and figure source data for our GNSS interferometric reflectometry (GNSS-IR) experiments at stations P031 and P033. For the processed data and available scripts, please contact the corresponding author listed in the manuscript.

## Study design and coverage

Our main analysis spans 1 August–30 September 2017 (61 calendar days). We calibrated the models on 2–31 August and applied the August settings to the September holdout. We also ran three five-day forward test blocks within August and evaluated satellite coverage at P031 in October.

| Analysis | P031 | P033 |
|---|---|---|
| Matched-arc calibration, 2–31 August | 18 usable days of 30 | 30 usable days of 30 |
| Pooled August forward tests | 9 scoring days of 15 | 15 scoring days of 15 |
| September holdout, seven satellites | 14 predictions and 14 scoring days of 30 | 30 predictions and 27 scoring days of 30 |

For the main configuration, we used GPS G01, G03, G11, G12, G13 and G28 with GLONASS R24 at P031, and GPS G05, G12, G18, G25, G27 and G29 with GLONASS R20 at P033. At P031, adding R21 and R22 increased the number of September scoring days from 14 to 28. In October, the seven- and nine-satellite configurations had 15 and 27 scoring days, respectively, including 15 shared dates. S7 and S8 denote equal and training-derived entropy weights for L1 and L2 within each satellite, respectively.

## Data sources and scoring

We used GPS and GLONASS observations from the Plate Boundary Observatory station archives and daily near-surface volumetric water content (VWC) from PBO H2O Release 2.5. We matched the reference records, timestamped at 12:00 UTC, to the corresponding observation date. Reference values were missing at P033 on 15, 23 and 24 September and at P031 on 30 and 31 October. We left missing values blank and scored dates with both an estimate and a reference value. We report paired comparisons on common dates.

The PBO H2O product and our GPS L2C benchmark both use reflected GPS L2C signals. We interpret the scores as measures of agreement with PBO H2O. See the [PBO H2O citation guidance](https://www.unavco.org/data/gps-gnss/derived-products/pbo-h2o/documentation/citation.html).

## Data package and figure reproduction

| File | Contents |
|---|---|
| `GNSS-IR_图表与重绘数据.xlsx` | 36 worksheets with daily retrievals, reference values, residuals, coverage flags, evaluation metrics, satellite configurations, track parameters, frequency weights and figure source data. Start with the `图表索引` worksheet. |
| `redraw_figures.py` | Script to regenerate six figure groups from the workbook. |
| `Figures/` | Six figure groups in PNG and PDF. Package figure labels follow the workbook index. |
| `弧段质控与运行配置.zip` | Arc quality-control summaries, selected arc phase values, run configurations and GPS L2C screening summaries. |

VWC, residuals, bias and RMSE are in cm³/cm³. Phase features and phase references are in radians. Residuals equal the estimate minus the reference, and bias is the mean residual. The paired ΔRMSE is RMSE(S8) minus RMSE(S7). The field `r` is Pearson correlation and is blank when undefined, including for constant predictions. DOY is day of year in 2017.

To regenerate the figures after obtaining the data package, place the workbook beside the script and run:

~~~bash
python -m pip install matplotlib pandas numpy openpyxl
python redraw_figures.py
~~~

The script writes PNG and PDF files to `Figures/`. Use `--svg` to also write SVG files.

---

## 中文说明

这份说明对应我们开展的 GPS–GLONASS 双频 GNSS-IR 土壤水分反演实验。处理后的结果数据和可用脚本可向论文通讯作者获取。

主实验使用 P031 和 P033 站 2017 年 8 月 1 日至 9 月 30 日的观测。我们用 8 月 2 日至 31 日校准模型，固定参数后进行 9 月留出验证，同时开展 8 月月内前向测试。P031 和 P033 的 9 月主配置分别有 14 和 27 个评分日。我们还针对 P031 比较了七星和九星配置，在 10 月分别得到 15 和 27 个评分日，其中 15 天为共同评分日。

参考值采用 PBO H2O Release 2.5 的近地表日体积含水量，并按 12:00 UTC 时间戳所在日期匹配。缺测值留空，评分使用同时有预测值和参考值的日期。残差为预测值减参考值，ΔRMSE 为 S8 的 RMSE 减 S7 的 RMSE。我们用这些指标衡量与 PBO H2O 产品的一致性。

结果工作簿有 36 个工作表，包含逐日反演、参考值、残差、覆盖标记、评价指标、卫星与轨迹参数及绘图数据。“图表索引”给出各图对应的数据表和字段。取得工作簿与重绘脚本后，按上方命令可重绘六组图件。弧段质控和运行配置可用于核对处理过程。

