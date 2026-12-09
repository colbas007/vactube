from pathlib import Path
import subprocess
import sys

import pytest

from validation.compare_pic_reference import relative_rmse, validate_metadata

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "validation" / "fixtures" / "pic_smoke" / "triode.csv"
COMPARATOR = ROOT / "validation" / "compare_pic_reference.py"


def test_local_fixture_requires_explicit_opt_in():
    command = [
        sys.executable,
        str(COMPARATOR),
        "--reference",
        str(FIXTURE),
    ]
    rejected = subprocess.run(
        command, cwd=ROOT, capture_output=True, text=True
    )
    assert rejected.returncode == 3
    assert "local smoke fixture is not accepted" in rejected.stderr

    smoke_test = subprocess.run(
        command + ["--allow-smoke-fixture"],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert smoke_test.returncode == 0
    assert "LOCAL SMOKE FIXTURE ONLY" in smoke_test.stdout
    assert "Anode relative RMSE:" in smoke_test.stdout
    assert "Grid relative RMSE:" in smoke_test.stdout


def test_external_pic_requires_sourced_acceptance_limits():
    metadata = {
        "dataset_kind": "external_pic",
        "source": "unit-test fixture only",
        "solver_version": "test",
        "geometry": "test geometry",
        "method": "test method",
        "conditions": "test conditions",
    }
    with pytest.raises(ValueError, match="acceptance_criteria_source"):
        validate_metadata(metadata)

    metadata["acceptance_criteria_source"] = "unit-test criterion"
    metadata["max_relative_rmse_ia"] = 0.1
    metadata["max_relative_rmse_ig"] = 0.2
    assert validate_metadata(metadata) == (0.1, 0.2)


def test_relative_rmse_uses_reference_norm_and_rejects_bad_shapes():
    assert relative_rmse([3.0, 4.0], [3.0, 5.0]) == pytest.approx(0.2)
    with pytest.raises(ValueError, match="equal nonzero length"):
        relative_rmse([1.0], [])
