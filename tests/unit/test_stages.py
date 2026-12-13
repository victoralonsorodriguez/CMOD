"""Unit tests for the stage layout, the planning of stage C and the stage chain of cmod run."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import cmod.cli as cli
from cmod.cli import EXIT_OK, EXIT_USAGE, main
from cmod.config import ConfigError
from cmod.pipeline_config import PipelineConfig, load_pipeline_config
from cmod.recover_run import load_recover_config, plan_tasks, recover, select_cubes, select_planes
from cmod.stages import input_dir, output_dir, run_root, target_dir
from cmod.synthetic.cube import SyntheticCube, cube_name, write_cube


def _stage(path: Path, status: str = "finished", results: bool = False) -> Path:
    path.mkdir(parents=True)
    (path / "config.yaml").write_text("{}\n")
    (path / "manifest.json").write_text(json.dumps({"status": status}))
    if results:
        (path / "results").mkdir()
    return path


def test_stage_directories(tmp_path: Path) -> None:
    run = tmp_path / "run"
    a = _stage(run / "A_fit", results=True)
    b = _stage(run / "B_synthetic")
    assert output_dir(run, "C") == run / "C_recovery"
    assert input_dir(run, "A") == a and input_dir(run, "B") == b
    assert input_dir(a, "A") == a  # the stage directory itself
    assert run_root(a) == run and run_root(b) == run
    with pytest.raises(ConfigError, match="has no stage C"):
        input_dir(run, "C")
    with pytest.raises(ConfigError, match="has no stage B"):
        input_dir(a, "B")


def test_a_stage_writes_into_its_run_once(tmp_path: Path) -> None:
    run = tmp_path / "run"
    _stage(run / "A_fit", results=True)
    assert target_dir(run, "B", "x", tmp_path / "runs", new_run=False, now=None) == run
    (run / "B_synthetic").mkdir()
    with pytest.raises(ConfigError, match="already has B_synthetic"):
        target_dir(run, "B", "x", tmp_path / "runs", new_run=False, now=None)
    other = target_dir(run, "B", "again", tmp_path / "runs", new_run=True, now=None)
    assert other.parent == tmp_path / "runs" and other.name.endswith("_again")


def _cube(n_planes: int, realization: int, galaxy: str = "IC719", program: str = "galfit") -> Any:
    shape = (n_planes, 5, 5)
    return SyntheticCube(
        image=np.zeros(shape), sigma=np.ones(shape),
        redshifts=[0.5 * (i + 1) for i in range(n_planes)], seeds=list(range(n_planes)),
        meta={"GALAXY": galaxy, "FILTER": "F444W", "PROGRAM": program, "REALIZ": realization,
              "PIXSCALE": 0.03, "MAGZP": 28.09},
    )  # fmt: skip


def _stage_b(run: Path, status: str = "finished") -> Path:
    b = _stage(run / "B_synthetic", status=status)
    for program in ("galfit", "imfit"):
        for realization in (0, 1):
            write_cube(b / "synthetic" / cube_name("IC719", "F444W", program, realization),
                       _cube(3, realization, program=program), ["image", "sigma"])  # fmt: skip
    return b


def test_stage_c_refits_every_cube_of_stage_b_by_default(tmp_path: Path) -> None:
    b = _stage_b(tmp_path / "run")
    cubes = select_cubes(b, load_recover_config())
    assert len(cubes) == 4 and {c.planes for c in cubes} == {3}
    tasks = plan_tasks(cubes, b, tmp_path / "run" / "C_recovery")
    assert tasks[0].label == "C IC719 F444W galfit r00"
    assert tasks[0].psf == b / "synthetic" / "psf_F444W.fits"
    assert tasks[0].truth == b / "truth" / "IC719.parquet"


def test_stage_c_takes_its_own_selection_within_stage_b(tmp_path: Path) -> None:
    b = _stage_b(tmp_path / "run")
    config = load_recover_config(overrides=[{"programs": ["imfit"], "realizations": [1]}])
    (cube,) = select_cubes(b, config)
    assert (cube.program, cube.realization) == ("imfit", 1)
    for override, match in (({"galaxies": ["M84"]}, "galaxies"),
                            ({"realizations": [0, 5]}, "realizations")):  # fmt: skip
        with pytest.raises(ConfigError, match=f"no synthetic cubes of {match}"):
            select_cubes(b, load_recover_config(overrides=[override]))


def test_stage_c_selects_planes_of_a_cube() -> None:
    cube = _cube(4, 0)  # z = 0.5, 1.0, 1.5, 2.0
    assert select_planes(cube, "all") is cube
    part = select_planes(cube, [1.0, 2.0])
    assert part.redshifts == [1.0, 2.0] and part.seeds == [1, 3]
    assert part.image.shape == (2, 5, 5) and part.mask is None
    with pytest.raises(ValueError, match="planes of the synthetic cube"):
        select_planes(cube, [0.75])


def test_stage_c_needs_a_finished_stage_b(tmp_path: Path) -> None:
    _stage_b(tmp_path / "run", status="interrupted")
    with pytest.raises(ConfigError, match="not a finished stage B"):
        recover(tmp_path / "run", load_recover_config())
    assert not (tmp_path / "run" / "C_recovery").exists()


@pytest.mark.parametrize(
    "argv",
    [
        ["run", "--stages", "A", "C"],  # C reads B
        ["run", "--stages", "B", "C"],  # a new run starts at A
        ["run", "missing.yaml", "--dry-run"],
        ["run", "--set", "B_synthetic.seed=-1", "--dry-run"],  # every section is validated
        ["run", "--resume", "x", "--dry-run"],
        ["fit", "--resume", "x", "--dry-run"],
    ],
)
def test_run_rejects_impossible_stage_chains(argv: list[str]) -> None:
    assert main(argv) == EXIT_USAGE


def test_run_resume_runs_only_the_missing_stages(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    run = tmp_path / "run"  # A and B finished, no C
    _stage(run / "A_fit", results=True)
    _stage(run / "B_synthetic")
    calls: list[tuple[str, Path, Any]] = []

    def fake(stage: str) -> Any:
        def call(source: Path, config: Any, argv: Any, console: Any, new_run: bool = False) -> bool:
            calls.append((stage, source, config))
            return True

        return call

    monkeypatch.setattr(cli, "_run_synthetic", fake("B"))
    monkeypatch.setattr(cli, "_run_recover", fake("C"))
    pipeline = tmp_path / "pipeline.yaml"
    pipeline.write_text("C_recovery: {start: inout}\n")
    assert main(["run", "--resume", str(run), str(pipeline)]) == EXIT_OK
    ((stage, source, config),) = calls
    assert (stage, source, config.start) == ("C", run, "inout")

    calls.clear()
    _stage(run / "C_recovery")
    assert main(["run", "--resume", str(run)]) == EXIT_OK
    assert calls == []  # everything finished
    # stage A keeps the run's settings
    assert main(["run", "--resume", str(run), "--set", "A_fit.workers=2"]) == EXIT_USAGE
    assert main(["run", "--resume", str(run), "--galaxies", "M84"]) == EXIT_USAGE
    assert main(["run", "--resume", str(run), "--workers", "2"]) == EXIT_OK


def test_pipeline_file_sections_are_settings_or_stage_files(tmp_path: Path) -> None:
    (tmp_path / "stages").mkdir()
    (tmp_path / "stages" / "b.yaml").write_text("realizations: 3\nseed: 5\n")
    pipeline = tmp_path / "pipe" / "p.yaml"
    pipeline.parent.mkdir()
    pipeline.write_text("stages: [A, B]\nA_fit: {galaxies: [M84]}\nB_synthetic: ../stages/b.yaml\n")
    later = tmp_path / "later.yaml"  # layered on top
    later.write_text("B_synthetic: {seed: 9}\n")
    config = load_pipeline_config([pipeline, later], [{"C_recovery": {"start": "inout"}}])
    assert config.stages == ["A", "B"] and config.A_fit.galaxies == ["M84"]
    assert (config.B_synthetic.realizations, config.B_synthetic.seed) == (3, 9)
    assert config.C_recovery.start == "inout"
    defaults = PipelineConfig()
    assert defaults.stages == ["A", "B", "C"] and defaults.A_fit.galaxies == "all"


@pytest.mark.parametrize(
    "text",
    ["stages: [A, C]\n", "stages: []\n", "D_other: {}\n", "B_synthetic: 3\n",
     "A_fit: {unknown: 1}\n", "C_recovery: missing.yaml\n"],
)  # fmt: skip
def test_invalid_pipeline_files_are_rejected(tmp_path: Path, text: str) -> None:
    path = tmp_path / "p.yaml"
    path.write_text(text)
    with pytest.raises(ConfigError):
        load_pipeline_config([path])


def test_the_run_section_sets_every_stage_and_a_stage_section_wins(tmp_path: Path) -> None:
    path = tmp_path / "p.yaml"
    path.write_text("run: {name: m84, galaxies: [M84], workers: 6, csv: true}\n"
                    "C_recovery: {workers: 2}\n")  # fmt: skip
    config = load_pipeline_config([path])
    for stage in (config.A_fit, config.B_synthetic, config.C_recovery):
        assert (stage.name, stage.galaxies, stage.csv) == ("m84", ["M84"], True)
    assert (config.A_fit.workers, config.B_synthetic.workers, config.C_recovery.workers) == (
        6, 6, 2,
    )  # fmt: skip
    # overrides: run.* like the file, a stage key wins over both
    later = load_pipeline_config([path], [{"run": {"workers": 8}}, {"B_synthetic": {"workers": 1}}])
    assert (later.A_fit.workers, later.B_synthetic.workers, later.C_recovery.workers) == (8, 1, 2)
    # with --resume stage A keeps the run's settings: run goes to B and C only
    resumed = load_pipeline_config([path], resume=True)
    assert resumed.A_fit.workers == 1 and resumed.B_synthetic.workers == 6
    bad = tmp_path / "bad.yaml"
    for text in ("run: {seed: 1}\n", "run: {workers: 0}\n"):  # a key of one stage; invalid
        bad.write_text(text)
        with pytest.raises(ConfigError):
            load_pipeline_config([bad])


def test_run_shortcut_options_set_every_stage(tmp_path: Path) -> None:
    path = tmp_path / "p.yaml"
    path.write_text("run: {workers: 6}\nB_synthetic: {workers: 3}\n")
    args = cli._parser().parse_args(["run", str(path), "--workers", "2", "--galaxies", "M84",
                                     "--max-frames", "5"])  # fmt: skip
    config = cli._pipeline_config(args)
    assert {config.A_fit.workers, config.B_synthetic.workers, config.C_recovery.workers} == {2}
    assert config.C_recovery.galaxies == ["M84"] and config.A_fit.max_frames == 5


def test_stage_commands_take_the_run_section_and_their_own_of_a_pipeline_file(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    (tmp_path / "b.yaml").write_text("seed: 5\nworkers: 3\n")
    pipeline = tmp_path / "p.yaml"
    pipeline.write_text("stages: [A, B]\nrun: {name: m84, galaxies: [M84], workers: 6}\n"
                        "A_fit: {max_frames: 4}\nB_synthetic: b.yaml\n")  # fmt: skip
    stage_file = tmp_path / "later.yaml"  # a stage file on top
    stage_file.write_text("realizations: 2\n")
    a, b, c = (cli._stage_settings([pipeline], s) for s in ("A", "B", "C"))
    assert a == [{"name": "m84", "galaxies": ["M84"], "workers": 6, "max_frames": 4}]
    assert b == [{"name": "m84", "galaxies": ["M84"], "workers": 3, "seed": 5}]
    assert c == [{"name": "m84", "galaxies": ["M84"], "workers": 6}]
    config = cli._synthetic_config([pipeline, stage_file], [{"seed": 7}])
    assert (config.name, config.workers, config.realizations, config.seed) == ("m84", 3, 2, 7)

    # the command line: cmod fit / synthetic / recover with a pipeline file
    assert main(["config", "--stage", "C", str(pipeline)]) == EXIT_OK
    assert "workers: 6" in capsys.readouterr().out
    assert main(["config", str(pipeline), "--workers", "1"]) == EXIT_OK
    out = capsys.readouterr().out
    assert "max_frames: 4" in out and "workers: 1" in out
    pipeline.write_text("run: {seed: 1}\n")  # a key of one stage in run
    with pytest.raises(ConfigError):
        cli._stage_settings([pipeline], "B")


def test_the_plot_setting_of_run_goes_to_stages_a_and_c(tmp_path: Path) -> None:
    path = tmp_path / "p.yaml"
    path.write_text("run: {plot: false}\n")
    config = load_pipeline_config([path])
    assert (config.A_fit.plot, config.C_recovery.plot) == (False, False)
    assert cli._stage_settings([path], "B") == [{}]  # stage B has no figures
    args = cli._parser().parse_args(["run", "--no-plot"])
    config = cli._pipeline_config(args)
    assert (config.A_fit.plot, config.C_recovery.plot) == (False, False)
