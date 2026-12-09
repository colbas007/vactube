from pathlib import Path
import subprocess
import sys
import tempfile

import pytest

vt = pytest.importorskip("vactube")
CFG = Path(__file__).parent.parent.parent / "configs" / "tubes" / "12ax7.yaml"
ROOT = Path(__file__).parent.parent.parent


def test_load_and_evaluate():
    dev = vt.Device(vt.load_tube(CFG))
    op = vt.OperatingPoint(); op.v = [0, -1, 250]
    r = dev.evaluate(op)
    assert r.i[2] > 0 and abs(sum(r.i)) < 1e-15


def test_named_api():
    dev = vt.Device(vt.load_tube(CFG))
    op = dev.op(G=-1.0, A=250.0, T=1050.0)
    assert op.v[dev.electrode_index("G")] == -1.0
    assert op.v[dev.electrode_index("A")] == 250.0
    assert op.v[dev.electrode_index("K")] == 0.0
    assert op.cathode_temperature_K == 1050.0
    r = dev.evaluate(op)
    assert r["A"] == pytest.approx(r.i[dev.electrode_index("A")])
    assert r["A"] == pytest.approx(dev.current(r, "A"))
    assert r["K"] < 0.0 and r["G"] <= 0.0 and r["A"] > 0.0
    with pytest.raises(Exception):
        r["nonexistent"]
    with pytest.raises(Exception):
        dev.op(X=1.0)


def test_electrode_order_independence():
    cfg = vt.load_tube(CFG)
    cfg_rev = vt.load_tube(CFG)
    cfg_rev.electrodes = list(reversed(cfg.electrodes))
    dev = vt.Device(cfg)
    dev2 = vt.Device(cfg_rev)
    op = dev.op(G=-1.0, A=250.0, T=1050.0)
    op2 = dev2.op(G=-1.0, A=250.0, T=1050.0)
    r = dev.evaluate(op)
    r2 = dev2.evaluate(op2)
    for name in ("K", "G", "A"):
        assert r[name] == pytest.approx(r2[name])
        assert dev.current(r, name) == pytest.approx(r[name])


def test_modules_registered():
    assert "space_charge_l0" in vt.available_modules()


def test_ecc83_fitted_datasheet_points():
    dev = vt.Device(vt.load_tube(ROOT / "configs" / "tubes" / "ecc83_mullard.yaml"))
    cases = (
        (-1.0, 100.0, 0.000500),
        (-2.0, 250.0, 0.001200),
    )
    for vg, va, ia_reference in cases:
        ia_model = dev.evaluate(dev.op(G=vg, A=va)).current("A")
        error = abs(ia_model - ia_reference) / ia_reference
        assert error < 0.10


def test_common_cathode_circuits():
    dev = vt.Device(vt.load_tube(CFG))
    start_results = []
    for initial_ia in (1e-6, 1e-3, 5e-4):
        result, _ = vt.circuits.operating_point_common_cathode(
            dev, Vb=250.0, Ra=100e3, Rk=1.5e3, Vg_dc=0.0, T=1050.0,
            initial_ia=initial_ia,
        )
        assert result.converged
        residual = result.ia - dev.evaluate(result.op).current("A")
        assert abs(residual) < 1e-12
        start_results.append(result.ia)

    assert max(start_results) - min(start_results) < 1e-12

    op_result, _ = vt.circuits.operating_point_common_cathode(
        dev, Vb=250.0, Ra=100e3, Rk=1.5e3, Vg_dc=0.0, T=1050.0
    )
    gm, rp, mu = vt.circuits.small_signal(dev, op_result.op)
    assert gm > 0.0
    assert rp > 0.0
    assert mu > 0.0

    av_bypassed = vt.circuits.voltage_gain_cathode_bypass(mu, rp, 100e3)
    av_unbypassed = vt.circuits.voltage_gain_no_cathode_bypass(mu, rp, 100e3, 1.5e3)
    assert av_bypassed < 0.0
    assert av_unbypassed < 0.0
    assert abs(av_unbypassed) < abs(av_bypassed)


def test_fit_parameters_synthetic():
    fit_cfg = vt.load_tube(CFG)
    true_distance = fit_cfg.geometry.d_cathode_grid_m * 1.12
    fit_cfg.geometry.d_cathode_grid_m = true_distance * 1.3
    truth_cfg = vt.load_tube(CFG)
    truth_cfg.geometry.d_cathode_grid_m = true_distance
    truth = vt.Device(truth_cfg)

    operating_points = [
        (vg, va)
        for vg in (-3.0, -2.0, -1.0, 0.0)
        for va in (100.0, 180.0, 260.0)
    ]
    noise = (0.99, 1.01, 1.0, 1.01, 0.99, 1.0, 0.995, 1.005, 1.0, 1.005, 0.995, 1.0)
    points = []
    for (vg, va), factor in zip(operating_points, noise):
        ia = truth.evaluate(truth.op(G=vg, A=va, T=truth_cfg.cathode_temperature_K)).current("A")
        points.append((vg, va, ia * factor))

    result = vt.fit_parameters(
        vt.Device(fit_cfg),
        points,
        parameter_names=("d_cathode_grid_m",),
        starts=((true_distance * 0.7,),),
        bounds={"d_cathode_grid_m": (true_distance * 0.5, true_distance * 1.5)},
    )
    assert result.success
    assert result.parameters["d_cathode_grid_m"] == pytest.approx(true_distance, rel=0.02)
    assert result.residual_jacobian.shape == (len(points), 1)
    assert result.correlation.shape == (1, 1)
    constrained = vt.fit_parameters(
        vt.Device(fit_cfg),
        points,
        parameter_names=("d_cathode_grid_m",),
        bounds={"d_cathode_grid_m": (true_distance * 0.5, true_distance * 0.95)},
    )
    assert constrained.success
    assert constrained.parameters["d_cathode_grid_m"] == pytest.approx(
        true_distance * 0.95, rel=1e-4
    )
    assert any("достигли заданных границ" in warning for warning in constrained.warnings)

    mu_cfg = vt.load_tube(CFG)
    initial_mu = vt.amplification_factor_planar(mu_cfg.geometry)
    true_mu = initial_mu * 1.1
    mu_truth_cfg = vt.load_tube(CFG)
    mu_truth_cfg.params = {"mu": true_mu}
    mu_truth = vt.Device(mu_truth_cfg)
    mu_points = [
        (vg, va, mu_truth.evaluate(mu_truth.op(G=vg, A=va)).current("A"))
        for vg, va in operating_points
    ]
    mu_result = vt.fit_parameters(
        mu_cfg,
        mu_points,
        parameter_names=("mu",),
        starts=((initial_mu * 1.3,),),
        bounds={"mu": (initial_mu * 0.5, initial_mu * 1.5)},
    )
    assert mu_result.success
    assert mu_result.parameters["mu"] == pytest.approx(true_mu, rel=1e-4)


def test_fit_parameters_validates_observations_and_bounds():
    dev = vt.Device(vt.load_tube(CFG))
    bounds = {"d_cathode_grid_m": (5e-5, 2.5e-4)}
    with pytest.raises(ValueError, match="NaN или бесконечность"):
        vt.fit_parameters(
            dev,
            [(float("nan"), 100.0, 1e-3)],
            parameter_names=("d_cathode_grid_m",),
            bounds=bounds,
        )
    with pytest.raises(ValueError, match="границы"):
        vt.fit_parameters(
            dev,
            [(-1.0, 100.0, 1e-3)],
            parameter_names=("d_cathode_grid_m",),
        )
    with pytest.raises(ValueError, match="Нулевые токи"):
        vt.fit_parameters(
            dev,
            [(-1.0, 100.0, 0.0)],
            parameter_names=("d_cathode_grid_m",),
            bounds=bounds,
        )


def test_fit_parameters_warns_on_unidentifiable_parameters():
    base_cfg = vt.load_tube(CFG)
    base_cfg.params = {"mu": 100.0}
    base_cfg.cathode_temperature_K = 1800.0
    truth_cfg = vt.load_tube(CFG)
    truth_cfg.params = {"mu": 100.0}
    truth_cfg.cathode_temperature_K = 1800.0

    truth_cfg.geometry.d_cathode_grid_m *= 1.1
    truth_cfg.geometry.cathode_area_m2 *= 1.21
    truth = vt.Device(truth_cfg)
    points = [
        (vg, va, truth.evaluate(truth.op(G=vg, A=va)).current("A"))
        for vg in (-2.0, -1.0, 0.0)
        for va in (100.0, 200.0, 300.0)
    ]

    result = vt.fit_parameters(
        base_cfg,
        points,
        parameter_names=("cathode_area_m2", "d_cathode_grid_m"),
        starts=((
            truth_cfg.geometry.cathode_area_m2,
            truth_cfg.geometry.d_cathode_grid_m,
        ),),
        bounds={
            "cathode_area_m2": (
                base_cfg.geometry.cathode_area_m2 * 0.5,
                base_cfg.geometry.cathode_area_m2 * 2.0,
            ),
            "d_cathode_grid_m": (
                base_cfg.geometry.d_cathode_grid_m * 0.5,
                base_cfg.geometry.d_cathode_grid_m * 2.0,
            ),
        },
    )
    assert result.success
    assert abs(result.correlation[0, 1]) > 0.995
    assert result.warnings


def test_validation_gates_report_external_status():
    pic = subprocess.run(
        [sys.executable, "validation/compare_pic_reference.py"],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert pic.returncode == 2
    assert "Validation blocked" in pic.stderr

    datasets = subprocess.run(
        [sys.executable, "validation/check_multigrid_data.py"],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert datasets.returncode == 0
    assert "Found licensed datasheet dataset" in datasets.stdout


def test_spice_export():
    dev = vt.Device(vt.load_tube(CFG))
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "ecc83.sub"
        vt.spice_subckt(
            dev,
            "ECC83_TEST",
            path,
            vg_range=(-2.0, 0.0, 1.0),
            va_range=(100.0, 200.0, 50.0),
        )
        text = path.read_text(encoding="utf-8")
        assert ".SUBCKT ECC83_TEST" in text
        assert "Bia 1 3" in text
        assert "Big 2 3" in text
        assert ".ENDS" in text


def test_plane_geometry_loading():
    with tempfile.TemporaryDirectory() as directory:
        tube = Path(directory) / "plane.yaml"
        tube.write_text(
            """
name: plane_test
cathode_temperature_K: 1050
geometry:
  cathode_area_m2: 1e-4
  planes:
    - electrode: K
      x_m: 0
    - electrode: G
      x_m: 0.0003
      grid: {pitch_m: 0.0002, wire_radius_m: 0.00002}
    - electrode: A
      x_m: 0.002
electrodes:
  - name: K
    role: cathode
    material: {name: oxide, work_function_eV: 1.5}
  - name: G
    role: grid
  - name: A
    role: anode
modules: [electrostatics_planes]
""".strip(),
            encoding="utf-8",
        )
        cfg = vt.load_tube(tube)
        dev = vt.Device(cfg)
        assert len(cfg.geometry.planes) == 3
        assert cfg.geometry.d_cathode_grid_m == pytest.approx(0.0003)
        assert cfg.geometry.d_grid_anode_m == pytest.approx(0.0017)
        op = dev.op(G=-1.0, A=250.0)
        result = dev.evaluate(op)
        assert result.diagnostics["mu"] > 0.0

        modules = ["electrostatics_planes", "thermionic_emission", "space_charge_l0"]
        truth_cfg = vt.load_tube(tube)
        truth_cfg.modules = modules
        truth_planes = list(truth_cfg.geometry.planes)
        grid_index = next(i for i, plane in enumerate(truth_planes) if plane.electrode == "G")
        anode_index = next(i for i, plane in enumerate(truth_planes) if plane.electrode == "A")
        true_distance = truth_cfg.geometry.d_cathode_grid_m * 1.15
        grid_anode_distance = (
            truth_planes[anode_index].x_m - truth_planes[grid_index].x_m
        )
        truth_planes[grid_index].x_m = true_distance
        truth_planes[anode_index].x_m = true_distance + grid_anode_distance
        truth_cfg.geometry.planes = truth_planes
        truth_cfg.geometry.d_cathode_grid_m = true_distance
        truth = vt.Device(truth_cfg)
        points = [
            (vg, va, truth.evaluate(truth.op(G=vg, A=va)).current("A"))
            for vg in (-2.0, -1.0, 0.0)
            for va in (100.0, 220.0)
        ]

        fit_cfg = vt.load_tube(tube)
        fit_cfg.modules = modules
        fit = vt.fit_parameters(
            fit_cfg,
            points,
            parameter_names=("d_cathode_grid_m",),
            bounds={"d_cathode_grid_m": (true_distance * 0.7, true_distance * 1.3)},
        )
        assert fit.success
        assert fit.parameters["d_cathode_grid_m"] == pytest.approx(true_distance, rel=1e-4)

def test_cli_curves_and_op():
    curves = subprocess.run(
        [
            sys.executable,
            "-m",
            "vactube",
            "curves",
            str(CFG),
            "--vg",
            "-1",
            "--va",
            "100:200:50",
            "--T",
            "1050",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    assert "Va_V" in curves.stdout
    op = subprocess.run(
        [
            sys.executable,
            "-m",
            "vactube",
            "op",
            str(CFG),
            "--vg",
            "-1",
            "--va",
            "250",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    assert "Ia =" in op.stdout
    assert "jacobian_method" in op.stdout
