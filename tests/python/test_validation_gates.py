from pathlib import Path

import pytest

from validation.check_multigrid_data import validate_dataset


def test_multigrid_data_gate_requires_license_notice(tmp_path: Path):
    (tmp_path / "curves.csv").write_text("v,a\n1,2\n", encoding="utf-8")
    (tmp_path / "dataset.meta.yaml").write_text(
        "source:\n  repository_license: MIT\n  license_notice: MISSING.md\n",
        encoding="utf-8",
    )

    with pytest.raises(SystemExit, match="license notice is missing"):
        validate_dataset(tmp_path)


def test_multigrid_data_gate_accepts_tracked_license_notice(tmp_path: Path):
    (tmp_path / "curves.csv").write_text("v,a\n1,2\n", encoding="utf-8")
    (tmp_path / "LICENSE.txt").write_text("license text", encoding="utf-8")
    (tmp_path / "dataset.meta.yaml").write_text(
        "source:\n  repository_license: MIT\n  license_notice: LICENSE.txt\n",
        encoding="utf-8",
    )

    assert validate_dataset(tmp_path) == 1
