"""Redraw the GNSS-IR supplementary figures from the accompanying Excel file."""

import argparse
import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, MultipleLocator

HERE = Path(__file__).resolve().parent
STATIONS = ["P031", "P033"]
MODELS = ["LR", "RBF", "RF"]
SCHEMES = ["S7", "S8"]
INK = "#203139"
MUTED = "#52616C"
GRID = "#E1E7EB"
STYLE = {
    "Ref": dict(color="#353F47", linestyle="-", marker=".", markersize=3.3, linewidth=1.0),
    "S7": dict(color="#006FA6", linestyle="-", marker="o", markersize=4.3,
               markerfacecolor="white", markeredgewidth=0.85, linewidth=1.05),
    "S8": dict(color="#B74A00", linestyle=(0, (3, 1.6)), marker="s", markersize=2.6,
               markeredgewidth=0.45, linewidth=1.05),
    "L2C": dict(color="#22795E", linestyle=(0, (4, 1.5, 1, 1.5)), marker="^", markersize=3.2, linewidth=1.0),
}
UNIT = "cm³/cm³"

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8, "text.color": INK, "axes.labelcolor": INK,
    "axes.edgecolor": MUTED, "axes.labelsize": 8.5, "axes.linewidth": 0.65,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "legend.frameon": False, "legend.fontsize": 8, "pdf.fonttype": 42,
    "ps.fonttype": 42, "svg.fonttype": "none", "savefig.facecolor": "white",
})


def panels(rows, height, gap=0.49):
    fig, axs = plt.subplots(rows, 2, figsize=(7.2, height), squeeze=False)
    fig.subplots_adjust(left=0.105, right=0.976, bottom=0.115, top=0.845, hspace=gap, wspace=0.24)
    for index, ax in enumerate(axs.flat):
        ax.set_title(chr(97 + index), loc="left", fontsize=10, fontweight="bold", pad=6)
        ax.grid(axis="y", color=GRID, linewidth=0.55)
    return fig, axs


def label(ax, value):
    ax.set_title(value, loc="center", fontsize=8.6, fontweight="bold", pad=6)


def key(fig, styles, captions):
    handles = [Line2D([], [], **STYLE[name]) for name in styles]
    fig.legend(handles, captions, loc="upper center", bbox_to_anchor=(0.54, 0.982),
               ncols=len(handles), handlelength=2.6, columnspacing=1.6)


def series(ax, x, y, name):
    ax.plot(x, y, **STYLE[name], zorder={"Ref": 2, "S7": 3, "S8": 4, "L2C": 3}[name])


def date_axis(ax, month, last, show=True):
    ticks = pd.to_datetime([f"2017-{month:02d}-{day:02d}" for day in (1, 8, 15, 22, 29)])
    ax.set_xticks(ticks, labels=[str(day) for day in (1, 8, 15, 22, 29)])
    ax.set_xlim(pd.Timestamp(2017, month, 1) - pd.Timedelta(hours=12),
                pd.Timestamp(2017, month, last) + pd.Timedelta(hours=12))
    ax.tick_params(labelbottom=show)
    ax.xaxis.set_minor_locator(mdates.DayLocator())
    ax.tick_params(which="minor", length=1.3)


def august(frame):
    fig, axs = panels(2, 4.25, gap=0.35)
    key(fig, ["Ref", "S7", "S8"], ["PBO H2O reference", "S7 equal weights", "S8 entropy weights"])
    features = frame[["feature_S7", "feature_S8"]]
    low, high = features.min().min(), features.max().max()
    for col, station in enumerate(STATIONS):
        d = frame[frame.station.eq(station)].sort_values("doy")
        for row, ax in enumerate(axs[:, col]):
            ax.set_xticks([213, 220, 227, 234, 241])
            ax.set_xlim(212.5, 243.5)
            ax.axvspan(212.5, 213.5, color="#EEF2F4", zorder=0)
            ax.tick_params(labelbottom=row == 1)
        label(axs[0, col], station)
        series(axs[0, col], d.doy, d.reference, "Ref")
        axs[0, col].set_ylim(0.025, 0.188)
        for scheme in SCHEMES:
            series(axs[1, col], d.doy, d[f"feature_{scheme}"], scheme)
        axs[1, col].set_ylim(low - 0.012, high + 0.015)
        axs[1, col].yaxis.set_major_locator(MaxNLocator(5))
        n = int((d.in_calibration_window & d.common_feature).sum())
        label(axs[1, col], f"{n}/30 valid calibration days")
        axs[1, col].set_xlabel("Day of year (2017)")
    axs[0, 0].set_ylabel(f"VWC ({UNIT})")
    axs[1, 0].set_ylabel("Fused phase feature (rad)")
    return fig


def paired(cal, forward):
    fig, axs = panels(2, 4.6, gap=0.55)
    all_models = ["#0079A6", "#8A4B91", "#32825F"]
    handles = [
        Line2D([], [], linestyle="none", marker="o", color="#697883", markerfacecolor="white",
               label="Original configuration"),
        Line2D([], [], linestyle="none", marker="s", color=INK, label="Matched arcs"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.54, 0.98), ncols=2)
    for col, station in enumerate(STATIONS):
        ax = axs[0, col]
        d = cal[cal.station.eq(station)].set_index("model").loc[MODELS]
        old = d.original_delta_rmse * 1000
        matched = d.matched_delta_rmse * 1000
        x = np.arange(len(MODELS))
        ax.vlines(x, np.minimum(old, matched), np.maximum(old, matched), color="#A8B6BD", linewidth=0.9)
        ax.scatter(x, old, s=29, edgecolor="#697883", facecolors="white", zorder=3)
        ax.scatter(x, matched, s=22, marker="s", color=INK, zorder=4)
        ax.set_xticks(x, MODELS)
        ax.set_xlim(-0.48, 2.48)
        ax.set_ylim(-1.07, 0.35)
        ax.yaxis.set_major_locator(MultipleLocator(0.25))
        label(ax, f"{station} · August calibration")

        ax = axs[1, col]
        f = forward[forward.station.eq(station)]
        order = ["Block 1", "Block 2", "Block 3", "Pooled"]
        fx = np.arange(4)
        ax.axvspan(2.53, 3.43, color="#EFF4F6", zorder=0)
        for i, (model, marker, color) in enumerate(zip(MODELS, ["o", "s", "^"], all_models)):
            r = f[f.model.eq(model)].set_index("block").loc[order]
            ax.scatter(fx + (i - 1) * 0.15, r.delta_rmse_S8_minus_S7 * 1000, marker=marker,
                       s=26, color=color, edgecolors="white", linewidths=0.3, zorder=3)
        n = f[f.model.eq("LR")].set_index("block").loc[order, "n_common_S7"]
        ax.set_xticks(fx, [f"{block}\n(n={int(count)})" for block, count in zip(order, n)])
        ax.set_xlim(-0.43, 3.43)
        ax.set_ylim(-3.25, 2.0)
        ax.yaxis.set_major_locator(MultipleLocator(1))
        label(ax, f"{station} · August forward test")
    for ax in axs.flat:
        ax.axhline(0, color=MUTED, linewidth=0.75, zorder=1)
    for ax in axs[:, 0]:
        ax.set_ylabel(f"ΔRMSE ($10^{{-3}}$ {UNIT})")
    handles = [Line2D([], [], linestyle="none", marker=marker, markersize=4.6, color=color, label=model)
               for model, marker, color in zip(MODELS, ["o", "s", "^"], all_models)]
    fig.subplots_adjust(bottom=0.185)
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.54, 0.020), ncols=3)
    return fig


def september(frame, residual=False):
    fig, axs = panels(3, 5.85, gap=0.42)
    styles = ["S7", "S8", "L2C"] if residual else ["Ref", "S7", "S8"]
    captions = ["S7 equal weights", "S8 entropy weights", "GPS L2C (common days)"] if residual else [
        "PBO H2O reference", "S7 equal weights", "S8 entropy weights"]
    key(fig, styles, captions)
    for col, station in enumerate(STATIONS):
        d = frame[frame.station.eq(station)].sort_values("date")
        n = int(d.common_for_all.sum())
        for row, model in enumerate(MODELS):
            ax = axs[row, col]
            if residual:
                ax.axhline(0, color=MUTED, linewidth=0.65, zorder=1)
                series(ax, d.date, d.error_L2C_common, "L2C")
                ax.set_ylim(-0.248, 0.090)
                ax.set_yticks([-0.2, -0.1, 0, 0.05])
            else:
                series(ax, d.date, d.reference, "Ref")
                ax.set_ylim(0.025, 0.335)
                ax.set_yticks([0.05, 0.15, 0.25])
            for scheme in SCHEMES:
                prefix = "error_" if residual else ""
                series(ax, d.date, d[f"{prefix}{scheme}_{model}"], scheme)
            label(ax, f"{station} · {model} · n={n}" if row == 0 else model)
            date_axis(ax, 9, 30, show=row == 2)
            if col == 0:
                ax.set_ylabel(f"{'Error' if residual else 'VWC'} ({UNIT})")
            if row == 2:
                ax.set_xlabel("September 2017")
    return fig


def baseline(daily, metrics):
    fig, axs = panels(2, 4.5, gap=0.54)
    handles = [Line2D([], [], marker=STYLE[s]["marker"], markersize=5.4,
                      color=STYLE[s]["color"], linestyle="none", label=s) for s in SCHEMES]
    handles.append(Line2D([], [], **STYLE["L2C"], label="GPS L2C"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.54, 0.98), ncols=3)
    for col, station in enumerate(STATIONS):
        d = daily[daily.station.eq(station)].sort_values("date")
        m = metrics[metrics.station.eq(station)].set_index("method")
        top, bottom = axs[:, col]
        loc = np.arange(3)
        s7 = m.loc[[f"S7_{model}" for model in MODELS], "rmse"].to_numpy()
        s8 = m.loc[[f"S8_{model}" for model in MODELS], "rmse"].to_numpy()
        top.plot([loc - 0.11, loc + 0.11], [s7, s8], color="#A8B6BD", linewidth=0.85, zorder=2)
        for shift, scheme, values in zip([-0.11, 0.11], SCHEMES, [s7, s8]):
            top.scatter(loc + shift, values, s=28, marker=STYLE[scheme]["marker"],
                        color=STYLE[scheme]["color"], linewidths=0, zorder=3)
        top.axhline(m.at["L2C", "rmse"], color=STYLE["L2C"]["color"], linestyle=STYLE["L2C"]["linestyle"],
                    linewidth=1.15)
        top.set_xticks(loc, MODELS)
        top.set_xlim(-0.46, 2.46)
        top.set_ylim(0, 0.10)
        top.set_yticks([0, 0.025, 0.05, 0.075, 0.1])
        label(top, f"{station} · common days (n={m.at['L2C', 'n_common']})")
        for y, key_name, color in [
            (3, "reference_available", STYLE["Ref"]["color"]),
            (2, "L2C_available", STYLE["L2C"]["color"]),
            (1, "S7_S8_available", STYLE["S7"]["color"]),
            (0, "common_for_all", INK),
        ]:
            bottom.scatter(d.date, np.repeat(y, len(d)), s=11, facecolors="none",
                           edgecolors="#C2CDD1", linewidths=0.55)
            avail = d[d[key_name]]
            bottom.scatter(avail.date, np.repeat(y, len(avail)), s=10, color=color, linewidths=0)
        bottom.set_ylim(-0.5, 3.5)
        bottom.set_yticks([0, 1, 2, 3], ["Common", "S7/S8", "L2C", "Reference"])
        bottom.tick_params(axis="y", length=0)
        if col:
            bottom.tick_params(labelleft=False)
        bottom.set_xlabel("September 2017")
        date_axis(bottom, 9, 30)
        label(bottom, f"{station} · daily coverage")
    axs[0, 0].set_ylabel(f"RMSE ({UNIT})")
    return fig


def october(coverage, common, daily):
    fig, axs = panels(2, 4.85, gap=0.62)
    key(fig, ["Ref", "S7", "S8"], ["PBO H2O reference", "S7 equal weights", "S8 entropy weights"])
    ax = axs[0, 0]
    ax.grid(False, axis="y")
    order = ["August calibration", "September test", "October test"]
    grey = ["#CBD9DE", "#56707A"]
    for offset, configuration, color in zip([-0.17, 0.17], ["7 satellites", "9 satellites"], grey):
        r = coverage[coverage.configuration.eq(configuration)].set_index("period").loc[order]
        x = np.arange(3) + offset
        ax.bar(x, r.prediction_days, width=0.3, facecolor=color, edgecolor=INK, linewidth=0.32,
               label=configuration)
        for xi, height, calendar_days in zip(x, r.prediction_days, r.calendar_days):
            ax.text(xi, height + 1.0, f"{height}/{calendar_days}", ha="center", va="bottom", fontsize=7.1)
    ax.set_xticks(range(3), ["Aug\ncalibration", "Sep\ntest", "Oct\ntest"])
    ax.set_ylim(0, 41)
    ax.set_yticks([0, 10, 20, 30])
    ax.set_ylabel("Days with estimates")
    label(ax, "P031 · calendar coverage")
    ax.legend(loc="upper center", ncols=2, fontsize=7.4, columnspacing=0.9, handlelength=1.1)

    ax = axs[0, 1]
    for i, scheme in enumerate(SCHEMES):
        tab = common[common.scheme.eq(scheme)].pivot(index="model", columns="configuration", values="rmse").loc[MODELS]
        x = np.arange(3) + (i - 0.5) * 0.23
        a, b = tab["7_satellites"], tab["9_satellites"]
        color = STYLE[scheme]["color"]
        ax.vlines(x, np.minimum(a, b), np.maximum(a, b), color=color, alpha=0.67, linewidth=1.0)
        mark = STYLE[scheme]["marker"]
        ax.scatter(x, a, marker=mark, edgecolor=color, facecolor="white", s=28, linewidth=1.0, zorder=3)
        ax.scatter(x, b, marker=mark, edgecolor=color, facecolor=color, s=24, linewidth=0.6, zorder=4)
    ax.set_xticks(range(3), MODELS)
    ax.set_ylim(0.062, 0.135)
    ax.set_yticks([0.07, 0.09, 0.11])
    ax.set_ylabel(f"RMSE ({UNIT})")
    label(ax, "October · common days (n=15)")
    handles = [
        Line2D([], [], linestyle="none", marker="o", markersize=4.6, markerfacecolor="white", color=INK, label="7 satellites"),
        Line2D([], [], linestyle="none", marker="o", markersize=4.6, color=INK, label="9 satellites"),
    ]
    ax.legend(handles=handles, loc="upper center", ncols=2, fontsize=7.4, columnspacing=0.9, handlelength=1.1)
    daily = daily.sort_values("date")
    for j, cfg in enumerate(["7_satellites", "9_satellites"]):
        ax = axs[1, j]
        series(ax, daily.date, daily.reference, "Ref")
        for scheme in SCHEMES:
            series(ax, daily.date, daily[f"{scheme}_LR_{cfg}"], scheme)
        ax.set_ylim(0.07, 0.369)
        ax.set_yticks([0.1, 0.2, 0.3])
        ax.set_xlabel("October 2017")
        date_axis(ax, 10, 31)
        label(ax, f"{cfg.replace('_', ' ')} · LR")
    axs[1, 0].set_ylabel(f"VWC ({UNIT})")
    fig.subplots_adjust(bottom=0.11)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, default=HERE / "GNSS-IR_图表与重绘数据.xlsx")
    parser.add_argument("--output", type=Path, default=HERE / "Figures")
    parser.add_argument("--dpi", type=int, default=600)
    parser.add_argument("--svg", action="store_true", help="Also export editable SVG files")
    parser.add_argument("--audit-scripts", type=Path, help="Optional directory with the alignment auditor")
    parser.add_argument("--audit-dir", type=Path, help="Optional directory for alignment reports")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.audit_scripts:
        sys.path.insert(0, str(args.audit_scripts))
        from audit_panel_alignment import require_matplotlib_panel_alignment
        if args.audit_dir:
            args.audit_dir.mkdir(parents=True, exist_ok=True)

    with pd.ExcelFile(args.workbook, engine="openpyxl") as book:
        sep = pd.read_excel(book, "FigS3S4S5_SeptDaily")
        figures = [
            ("FigS1_August_features", august(pd.read_excel(book, "FigS1_August"))),
            ("FigS2_Paired_RMSE", paired(pd.read_excel(book, "FigS2_CalDelta"),
                                        pd.read_excel(book, "FigS2_ForwardDelta"))),
            ("FigS3_September_predictions", september(sep)),
            ("FigS4_September_residuals", september(sep, residual=True)),
            ("FigS5_L2C_benchmark", baseline(sep, pd.read_excel(book, "FigS5_L2Cmetrics"))),
            ("FigS6_P031_GLONASS_coverage", october(pd.read_excel(book, "FigS6_P031Coverage"),
                                                  pd.read_excel(book, "FigS6_OctCommon"),
                                                  pd.read_excel(book, "FigS6_OctDaily"))),
        ]
    for name, fig in figures:
        if args.audit_scripts:
            fig.canvas.draw()
            require_matplotlib_panel_alignment(
                fig, strict=True,
                json_out=(args.audit_dir / f"{name}.alignment.json") if args.audit_dir else None)
        fig.savefig(args.output / f"{name}.pdf")
        if args.dpi == 600:
            fig.savefig(args.output / f"{name}.png", dpi=600)
        else:
            fig.savefig(args.output / f"{name}.png", dpi=args.dpi)
        if args.svg:
            fig.savefig(args.output / f"{name}.svg")
        plt.close(fig)
        print(name)


if __name__ == "__main__":
    main()
