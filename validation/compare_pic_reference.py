"""Сравнение численной модели с внешним PIC-эталоном (D6)."""

import argparse
import csv
import json
import math
import sys
from pathlib import Path
from typing import Optional

import vactube as vt


def load_points(path: Path) -> list[dict[str, float]]:
    if not path.exists():
        raise FileNotFoundError(f"PIC reference not found: {path}")
    points = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"vg_V", "va_V", "ia_A", "ig_A"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(
                "PIC reference must contain columns vg_V,va_V,ia_A,ig_A"
            )
        for line_number, row in enumerate(reader, start=2):
            try:
                point = {
                    "vg_V": float(row["vg_V"]),
                    "va_V": float(row["va_V"]),
                    "ia_A": float(row["ia_A"]),
                    "ig_A": float(row["ig_A"]),
                }
            except (TypeError, ValueError) as error:
                raise ValueError(
                    f"PIC reference contains an invalid number at line {line_number}"
                ) from error
            if not all(math.isfinite(value) for value in point.values()):
                raise ValueError(
                    f"PIC reference contains a non-finite value at line {line_number}"
                )
            points.append(point)
    return points


def load_metadata(path: Path) -> dict[str, object]:
    metadata_path = path.with_suffix(".meta.json")
    if not metadata_path.exists():
        raise FileNotFoundError(
            f"PIC provenance metadata not found: {metadata_path}"
        )
    with metadata_path.open("r", encoding="utf-8") as handle:
        metadata = json.load(handle)
    if not isinstance(metadata, dict):
        raise ValueError("PIC provenance metadata must be a JSON object")
    return metadata


def validate_metadata(
    metadata: dict[str, object], allow_smoke_fixture: bool = False
) -> Optional[tuple[float, float]]:
    dataset_kind = metadata.get("dataset_kind")
    if dataset_kind == "local_smoke_fixture":
        if not allow_smoke_fixture:
            raise ValueError(
                "local smoke fixture is not accepted by the release gate"
            )
        return None

    if dataset_kind != "external_pic":
        raise ValueError(
            "PIC data must declare dataset_kind=external_pic"
        )
    required_provenance = (
        "source", "solver_version", "geometry", "method", "conditions",
        "acceptance_criteria_source",
    )
    missing = [
        key for key in required_provenance
        if not metadata.get(key)
    ]
    if missing:
        raise ValueError(
            "external PIC metadata is missing: " + ", ".join(missing)
        )
    ia_limit = metadata.get("max_relative_rmse_ia")
    ig_limit = metadata.get("max_relative_rmse_ig")
    for key, value in (
        ("max_relative_rmse_ia", ia_limit),
        ("max_relative_rmse_ig", ig_limit),
    ):
        if (
            isinstance(value, bool)
            or not isinstance(value, (int, float))
            or not math.isfinite(value)
            or value <= 0.0
        ):
            raise ValueError(f"external PIC metadata requires positive {key}")
    return float(ia_limit), float(ig_limit)


def relative_rmse(reference: list[float], model: list[float]) -> float:
    if len(reference) != len(model) or not reference:
        raise ValueError(
            "PIC and model current arrays must have equal nonzero length"
        )
    if not all(math.isfinite(value) for value in reference + model):
        raise ValueError("PIC comparison currents must be finite")
    reference_power = sum(value * value for value in reference)
    if not math.isfinite(reference_power) or reference_power <= 0.0:
        raise ValueError("PIC reference currents must have a nonzero finite norm")
    squared_error = sum(
        (model_value - reference_value) ** 2
        for model_value, reference_value in zip(model, reference)
    )
    if not math.isfinite(squared_error):
        raise ValueError("PIC comparison error norm is not finite")
    return math.sqrt(squared_error / reference_power)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reference",
        type=Path,
        help="путь к CSV с sidecar-файлом .meta.json",
    )
    parser.add_argument(
        "--allow-smoke-fixture",
        action="store_true",
        help="разрешить локальный fixture только для проверки CLI",
    )
    args = parser.parse_args(argv)
    if args.allow_smoke_fixture and args.reference is None:
        parser.error("--allow-smoke-fixture requires an explicit --reference")

    repository_root = Path(__file__).resolve().parents[1]
    pic_path = args.reference or (
        repository_root / "validation" / "pic_reference" / "triode.csv"
    )
    try:
        pic_points = load_points(pic_path)
        metadata = load_metadata(pic_path)
        acceptance_limits = validate_metadata(
            metadata, allow_smoke_fixture=args.allow_smoke_fixture
        )
    except FileNotFoundError as error:
        print(f"Validation blocked: {error}", file=sys.stderr)
        return 2
    except (ValueError, KeyError) as error:
        print(f"PIC reference rejected: {error}", file=sys.stderr)
        return 3
    if not pic_points:
        print("PIC reference is empty", file=sys.stderr)
        return 3
    cfg_path = repository_root / "configs" / "tubes" / "ecc83_mullard.yaml"
    dev = vt.Device(vt.load_tube(cfg_path))
    anode_reference = []
    anode_model = []
    grid_reference = []
    grid_model = []
    for point in pic_points:
        op = dev.op(G=point["vg_V"], A=point["va_V"], T=1050.0)
        result = dev.evaluate(op)
        anode_reference.append(point["ia_A"])
        anode_model.append(float(result.current("A")))
        grid_reference.append(point["ig_A"])
        grid_model.append(float(result.current("G")))
    anode_rmse = relative_rmse(anode_reference, anode_model)
    grid_rmse = relative_rmse(grid_reference, grid_model)
    print(f"PIC reference points: {len(pic_points)}")
    print(f"Anode relative RMSE: {anode_rmse:.6f}")
    print(f"Grid relative RMSE: {grid_rmse:.6f}")
    if acceptance_limits is None:
        print(
            "LOCAL SMOKE FIXTURE ONLY: this is not PIC validation."
        )
    else:
        print(
            "PIC provenance: external dataset metadata accepted; "
            f"acceptance source: {metadata['acceptance_criteria_source']}"
        )
        ia_limit, ig_limit = acceptance_limits
        if anode_rmse > ia_limit or grid_rmse > ig_limit:
            print(
                "PIC comparison exceeds metadata acceptance limits "
                f"(Ia {anode_rmse:.6f}/{ia_limit:.6f}; "
                f"Ig {grid_rmse:.6f}/{ig_limit:.6f})",
                file=sys.stderr,
            )
            return 4
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
