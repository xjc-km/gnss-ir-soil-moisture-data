"""Replay S7/S8 fusion and retrieval from archived, quality-screened arc phases."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import fusion_models as fusion

ROOT = Path(__file__).resolve().parents[1]
PHASE_COLUMNS = ["phase_l1_rad", "phase_l2_rad"]
SCHEMES = ("S7", "S8")


def date_range(first, last):
    """Convert an inclusive date range in 2017 to day-of-year values."""
    return pd.date_range(first, last).dayofyear.to_numpy()


def load_configurations(data_dir):
    august = json.loads((data_dir / "august_september_run.json").read_text(encoding="utf-8"))
    october = json.loads((data_dir / "october_run.json").read_text(encoding="utf-8"))
    configurations = august["configuration"]
    for name, settings in october["configuration"].items():
        configurations.append({
            "station": "P031",
            "split": f"Oct_{name}",
            "arc_split": "october_fixed_P031",
            "satellites": settings["gps"] + settings["glonass"],
            "training_first": october["august_first"],
            "training_last": october["august_last"],
            "test_first": october["october_first"],
            "test_last": october["october_last"],
            "n_training_effective": settings["n_fit"],
        })
    return configurations


def replay_configuration(config, arcs, reference):
    station, split = config["station"], config["split"]
    arc_split = config.get("arc_split", split)
    training = date_range(config["training_first"], config["training_last"])
    testing = date_range(config["test_first"], config["test_last"])
    days = np.union1d(training, testing)
    if split == "Exp1_August_paired":
        days = np.union1d(days, [213])

    selected = arcs.loc[
        arcs.station.eq(station)
        & arcs.split.eq(arc_split)
        & arcs.training_track_qc.eq("ok")
        & arcs.doy.isin(days)
    ]
    by_satellite_day = selected.groupby(["doy", "satellite"])
    daily = by_satellite_day[PHASE_COLUMNS].mean().join(
        by_satellite_day.size().rename("n_arcs")
    ).reset_index()
    paired, _ = fusion.feature_pair(
        daily, reference, training, config["satellites"], split, station, days=days
    )
    paired["reference"] = reference.reindex(paired.doy).to_numpy(dtype=float)
    paired["role"] = np.select(
        [paired.doy.isin(training), paired.doy.isin(testing)],
        ["fit", "test"],
        default="overview",
    )
    usable_training = paired.loc[
        paired.role.eq("fit") & paired.S7.notna() & paired.reference.notna()
    ]
    if len(usable_training) != config["n_training_effective"]:
        raise ValueError(f"{station} {split}: unexpected number of calibration days")

    predictions = []
    for scheme in SCHEMES:
        models = fusion.fit_models(
            usable_training[scheme].to_numpy(), usable_training.reference.to_numpy()
        )
        daily_output = paired.drop(columns=list(SCHEMES)).assign(
            station=station, split=split, scheme=scheme, feature=paired[scheme],
            date=paired.doy.map(fusion.iso),
        )
        available = daily_output.feature.notna()
        for model, (predict, _) in models.items():
            output = daily_output.assign(model=model, predicted=np.nan)
            output.loc[available, "predicted"] = predict(output.loc[available, "feature"].to_numpy())
            output["error"] = output.predicted - output.reference
            predictions.append(output)
    return pd.concat(predictions, ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "outputs" / "fusion_replay")
    args = parser.parse_args()
    data = ROOT / "data"
    august = pd.read_csv(data / "arc_phases_aug_sep.csv.gz", float_precision="round_trip")
    october = pd.read_csv(data / "arc_phases_oct_p031.csv.gz", float_precision="round_trip")
    arcs = pd.concat([august, october.assign(station="P031")], ignore_index=True)
    reference = pd.read_csv(data / "reference_vwc.csv", float_precision="round_trip")
    series = {
        station: rows.set_index("doy")["vwc"]
        for station, rows in reference.groupby("station")
    }
    predictions = pd.concat([
        replay_configuration(config, arcs, series[config["station"]])
        for config in load_configurations(data)
    ], ignore_index=True)
    metrics = []
    evaluation = predictions.loc[predictions.role.ne("overview")]
    for (station, split, role), rows in evaluation.groupby(["station", "split", "role"]):
        metrics.extend(fusion.score(rows, split, station, role))

    args.output.mkdir(parents=True, exist_ok=True)
    predictions.to_csv(args.output / "daily_predictions.csv", index=False)
    pd.DataFrame(metrics).to_csv(args.output / "metrics.csv", index=False)
    print(f"Wrote {len(predictions)} prediction rows and {len(metrics)} metric rows to {args.output}")


if __name__ == "__main__":
    main()
