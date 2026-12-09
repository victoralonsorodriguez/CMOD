"""cmod synthetic and cmod recover end to end on a small stage-A table (GALFIT and IMFIT)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pandas as pd
import pytest

from cmod.cli import EXIT_OK, EXIT_USAGE, main
from cmod.config import ConfigError, RunConfig, dump_config
from cmod.synthetic.cube import read_cube
from cmod.synthetic_run import load_synthetic_config, synthetic


def _stage_a_run(path: Path) -> Path:
    """A run with a finished stage A of IC719 F444W, three frames (no cube needed)."""
    run = path / "stage_a"
    a_dir = run / "A_fit"
    (a_dir / "results").mkdir(parents=True)
    (a_dir / "config.yaml").write_text(
        dump_config(RunConfig(galaxies=["IC719"], filters=["F444W"]))
    )
    rows = []
    for program in ("galfit", "imfit"):
        for z in (0.0, 0.5, 1.0):
            rows.append({
                "galaxy": "IC719", "filter": "F444W", "program": program, "stage": "A",
                "z": z, "status": "ok", "suspect": "", "r_e": 40.0, "r_e_arcsec": 8.0,
                "r_e_kpc": 1.2, "n": 1.8,
                "axis_ratio": 0.5, "ellipticity": 0.5, "pa_deg": 40.0,
                "magnitude": 11.0 if program == "galfit" else math.nan,
                "i_e": math.nan if program == "galfit" else 90.0,
            })  # fmt: skip
    pd.DataFrame(rows).to_parquet(a_dir / "results" / "IC719.parquet")
    return run


@pytest.mark.galfit
@pytest.mark.imfit
@pytest.mark.slow
def test_cmod_synthetic_and_recover_write_truth_cubes_and_results(tmp_path: Path) -> None:
    stage_a = _stage_a_run(tmp_path)
    argv = ["synthetic", str(stage_a), "--runs-dir", str(tmp_path / "runs"), "--name", "t",
            "--new-run", "--redshifts", "0.5", "1.0", "--realizations", "2",
            "--set", "target.image_size=101", "--set", "background.sigma=0.001"]  # fmt: skip
    assert main(argv) == EXIT_OK
    (run,) = (tmp_path / "runs").iterdir()
    assert sorted(p.name for p in run.iterdir()) == ["B_synthetic", "cmod.log"]
    b = run / "B_synthetic"
    truth = pd.read_parquet(b / "truth" / "IC719.parquet")
    assert len(truth) == 4 and (truth["status"] == "ok").all()
    assert (truth["pixel_scale"] == 0.03).all()  # F444W: JWST NIRCam in the catalogue
    assert (b / "synthetic" / "psf_F444W.fits").is_file()
    cube = read_cube(b / "synthetic" / "IC719_F444W_imfit_r01.fits")
    assert cube.redshifts == [0.5, 1.0] and cube.image.shape == (2, 101, 101)
    manifest_b = json.loads((b / "manifest.json").read_text())
    assert manifest_b["status"] == "finished"
    assert manifest_b["stage_a"]["run"] == str(stage_a / "A_fit")
    assert manifest_b["targets"]["F444W"]["telescope"] == "JWST_NIRCam"
    assert manifest_b["targets"]["F444W"]["noise_sigma"] == 0.001
    assert len(manifest_b["tasks"]) == 2  # one per (cube, program)
    assert sorted(p.name for p in (b / "logs").iterdir())[0] == "IC719_F444W_galfit.log"

    # stage C into the same run, with its own workers
    assert main(["recover", str(run), "--workers", "2"]) == EXIT_OK
    c = run / "C_recovery"
    results = pd.read_parquet(c / "results" / "IC719.parquet")
    assert len(results) == 8 and (results["status"] == "ok").all()
    assert set(results["realization"]) == {0, 1}
    # little noise: the injected R_e and n come back
    assert (results["r_e"] / results["true_r_e"]).between(0.95, 1.05).all()
    assert (results["n"] / results["true_n"]).between(0.9, 1.1).all()
    manifest_c = json.loads((c / "manifest.json").read_text())
    assert manifest_c["status"] == "finished" and len(manifest_c["tasks"]) == 4  # per cube
    assert manifest_c["stage_b"]["run"] == str(b)
    assert not (c / "checkpoints").exists()
    assert (c / "logs" / "IC719_F444W_imfit_r01.log").is_file()
    assert main(["recover", str(run)]) == EXIT_USAGE  # C_recovery/ exists

    # another refit of the same cubes, in a new run: one plane, one realization, galfit
    argv = ["recover", str(run), "--new-run", "--runs-dir", str(tmp_path / "again"),
            "--programs", "galfit", "--realizations", "1", "--redshifts", "1.0"]  # fmt: skip
    assert main(argv) == EXIT_OK
    (again,) = (tmp_path / "again").iterdir()
    results = pd.read_parquet(again / "C_recovery" / "results" / "IC719.parquet")
    assert len(results) == 1 and results.iloc[0][["program", "realization", "z"]].tolist() == [
        "galfit", 1, 1.0,
    ]  # fmt: skip


@pytest.mark.galfit
@pytest.mark.imfit
@pytest.mark.slow
def test_synthetic_writes_b_synthetic_next_to_a_fit(tmp_path: Path) -> None:
    run = _stage_a_run(tmp_path)
    config = load_synthetic_config(overrides=[{"redshifts": [0.5], "programs": ["galfit"],
                                               "target": {"image_size": 101}}])  # fmt: skip
    report = synthetic(run, config)
    assert report.ok and report.run_dir == run
    assert sorted(p.name for p in run.iterdir()) == ["A_fit", "B_synthetic", "cmod.log"]
    with pytest.raises(ConfigError, match="already has B_synthetic"):
        synthetic(run, config)
