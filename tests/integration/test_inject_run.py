"""cmod inject end to end on a small stage-A table (needs GALFIT and IMFIT)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pandas as pd
import pytest

from cmod.cli import EXIT_OK, main
from cmod.config import ConfigError, RunConfig, dump_config
from cmod.inject import inject, load_inject_config
from cmod.synthetic.cube import read_cube


def _stage_a_run(path: Path) -> Path:
    """A finished stage-A run of IC719 F444W with three frames (no cube needed)."""
    run = path / "stage_a"
    (run / "results").mkdir(parents=True)
    (run / "config.yaml").write_text(dump_config(RunConfig(galaxies=["IC719"], filters=["F444W"])))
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
    pd.DataFrame(rows).to_parquet(run / "results" / "IC719.parquet")
    return run


@pytest.mark.galfit
@pytest.mark.imfit
@pytest.mark.slow
def test_cmod_inject_writes_truth_cubes_and_results(tmp_path: Path) -> None:
    stage_a = _stage_a_run(tmp_path)
    argv = ["inject", str(stage_a), "--runs-dir", str(tmp_path / "runs"), "--name", "t",
            "--redshifts", "0.5", "1.0", "--realizations", "2", "--workers", "2",
            "--set", "target.image_size=101", "--set", "background.sigma=0.001"]  # fmt: skip
    assert main(argv) == EXIT_OK
    (run,) = (tmp_path / "runs").iterdir()
    assert sorted(p.name for p in run.iterdir()) == ["B", "C", "cmod.log"]
    truth = pd.read_parquet(run / "B" / "truth" / "IC719.parquet")
    assert len(truth) == 4 and (truth["status"] == "ok").all()
    assert (truth["pixel_scale"] == 0.03).all()  # F444W: JWST NIRCam in the catalogue
    assert (run / "B" / "synthetic" / "psf_F444W.fits").is_file()
    cube = read_cube(run / "B" / "synthetic" / "IC719_F444W_imfit_r01.fits")
    assert cube.redshifts == [0.5, 1.0] and cube.image.shape == (2, 101, 101)
    results = pd.read_parquet(run / "C" / "results" / "IC719.parquet")
    assert len(results) == 8 and (results["status"] == "ok").all()
    assert set(results["realization"]) == {0, 1}
    # little noise: the injected R_e and n come back
    assert (results["r_e"] / results["true_r_e"]).between(0.95, 1.05).all()
    assert (results["n"] / results["true_n"]).between(0.9, 1.1).all()
    manifest_b = json.loads((run / "B" / "manifest.json").read_text())
    assert manifest_b["status"] == "finished"
    assert manifest_b["stage_a"]["run"] == str(stage_a)
    assert manifest_b["targets"]["F444W"]["telescope"] == "JWST_NIRCam"
    assert manifest_b["targets"]["F444W"]["noise_sigma"] == 0.001
    assert len(manifest_b["tasks"]) == 2  # one per (cube, program)
    manifest_c = json.loads((run / "C" / "manifest.json").read_text())
    assert manifest_c["status"] == "finished" and len(manifest_c["tasks"]) == 4  # per cube
    assert not (run / "C" / "checkpoints").exists()
    assert sorted(p.name for p in (run / "B" / "logs").iterdir())[0] == "IC719_F444W_galfit.log"
    assert (run / "C" / "logs" / "IC719_F444W_imfit_r01.log").is_file()


@pytest.mark.galfit
@pytest.mark.imfit
@pytest.mark.slow
def test_inject_into_a_run_puts_b_and_c_next_to_a(tmp_path: Path) -> None:
    stage_a = _stage_a_run(tmp_path)
    run = tmp_path / "run"
    (run / "A").mkdir(parents=True)
    for item in stage_a.iterdir():  # a run with the A/ layout
        item.rename(run / "A" / item.name)
    config = load_inject_config(overrides=[{"redshifts": [0.5], "programs": ["galfit"],
                                            "target": {"image_size": 101}}])  # fmt: skip
    report = inject(run, config, run_dir=run)
    assert report.ok
    assert sorted(p.name for p in run.iterdir()) == ["A", "B", "C", "cmod.log"]
    with pytest.raises(ConfigError, match="already has stages B and C"):
        inject(run, config, run_dir=run)
