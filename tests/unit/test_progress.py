"""Unit tests for cmod.progress (rich bars, rendered to a string)."""

from __future__ import annotations

import io
from pathlib import Path

from rich.console import Console

from cmod.cubes import CubeFile
from cmod.progress import ProgressBars
from cmod.run import CubeOutcome, CubeTask


def _task(filter_name: str, frames: int) -> CubeTask:
    cube = CubeFile("M84", filter_name, Path(f"{filter_name}.fits"))
    return CubeTask(cube, "galfit", Path("w"), Path("t.parquet"), Path("l.log"), frames)


def _outcome(filter_name: str, status: str = "ok") -> CubeOutcome:
    return CubeOutcome("M84", filter_name, "galfit", status, 0, 0, 1.0, None)  # type: ignore[arg-type]


def test_bars_follow_the_cubes_and_the_total() -> None:
    out = io.StringIO()
    bars = ProgressBars(Console(file=out, force_terminal=True, width=120))
    progress = bars._progress
    with bars:
        bars.start([_task("F150W", 4), _task("EucVISab", 4)])
        total = progress.tasks[0]
        assert (total.description, total.total, total.completed) == ("all frames", 8, 0)

        bars.update("M84 F150W galfit", 0, 4, 0.0)
        bars.update("M84 F150W galfit", 3, 4, 0.1)
        cube = progress.tasks[1]
        assert (cube.description, cube.completed, cube.fields["status"]) == (
            "M84 F150W galfit",
            3,
            "z=0.10",
        )
        assert total.completed == 3

        bars.finish(_outcome("F150W"))
        bars.update("M84 F150W galfit", 4, 4, 0.15)  # late event: ignored
        assert [t.description for t in progress.tasks] == ["all frames"]
        assert total.completed == 4  # the frame never reported counts once the cube ended

        bars.finish(_outcome("EucVISab", "failed"))  # failed before any frame
        assert total.completed == 8
    assert "all frames" in out.getvalue()
    assert "100%" in out.getvalue()  # percentage column


def test_a_stage_prints_a_heading_and_names_its_total_bar() -> None:
    out = io.StringIO()
    bars = ProgressBars(Console(file=out, force_terminal=True, width=120))
    with bars:
        bars.stage("A", "Sérsic fits of the MUSE cubes")
        bars.start([_task("F150W", 4)])
        assert bars._progress.tasks[0].description == "stage A"
    text = out.getvalue()
    assert "Stage A" in text and "Sérsic fits of the MUSE cubes" in text
    assert "─" in text  # drawn as a rule
