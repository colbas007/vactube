"""Gate реальных данных для тетрода/пентода (E4)."""

from pathlib import Path

import yaml


DATASETS = (
    Path("validation/reference_data/tetrode"),
    Path("validation/reference_data/pentode"),
)


def available() -> list[Path]:
    datasets: list[Path] = []
    for root in DATASETS:
        if not root.exists():
            continue
        for csv_path in root.rglob("*.csv"):
            dataset = csv_path.parent
            if dataset not in datasets:
                datasets.append(dataset)
    return datasets


def validate_dataset(dataset: Path) -> int:
    metadata_files = list(dataset.glob("*.meta.yaml"))
    csv_files = list(dataset.glob("*.csv"))
    if not metadata_files:
        raise SystemExit(f"Dataset found but metadata is missing: {dataset}")
    if len(metadata_files) != 1:
        raise SystemExit(f"Dataset must have exactly one metadata file: {dataset}")
    if not csv_files:
        raise SystemExit(f"Dataset metadata found but no CSV files exist: {dataset}")

    metadata_path = metadata_files[0]
    try:
        metadata = yaml.safe_load(metadata_path.read_text(encoding="utf-8"))
    except yaml.YAMLError as exc:
        raise SystemExit(f"Invalid dataset metadata {metadata_path}: {exc}") from exc
    source = metadata.get("source") if isinstance(metadata, dict) else None
    if not isinstance(source, dict) or not source.get("repository_license"):
        raise SystemExit(f"Dataset license is missing from metadata: {metadata_path}")
    notice = source.get("license_notice")
    if not isinstance(notice, str) or not (metadata_path.parent / notice).is_file():
        raise SystemExit(f"Dataset license notice is missing: {metadata_path}")
    return len(csv_files)


if __name__ == "__main__":
    datasets = available()
    if not datasets:
        raise SystemExit(
            "No real tetrode/pentode datasets found. "
            "Do not claim validation; provide data and metadata first."
        )
    for dataset in datasets:
        csv_count = validate_dataset(dataset)
        print(f"Found licensed datasheet dataset: {dataset}")
        print(f"  CSV files: {csv_count}")
