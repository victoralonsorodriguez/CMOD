"""Progress bars of a run on the terminal (rich), fed by :class:`cmod.run.RunProgress` events.

One bar per running cube (removed when the cube ends) and one for every frame of the run.
Thread-safe: in parallel runs the events of the workers arrive through a parent thread.
"""

from __future__ import annotations

import threading
from collections.abc import Sequence
from types import TracebackType
from typing import TYPE_CHECKING

from rich.console import Console
from rich.progress import (
    BarColumn,
    MofNCompleteColumn,
    Progress,
    TaskID,
    TaskProgressColumn,
    TextColumn,
    TimeElapsedColumn,
    TimeRemainingColumn,
)

if TYPE_CHECKING:
    from cmod.run import CubeOutcome, CubeTask

__all__ = ["ProgressBars"]

TOTAL = "all frames"


class ProgressBars:
    """Live progress bars; use as a context manager around :func:`cmod.run.run`."""

    def __init__(self, console: Console) -> None:
        self._progress = Progress(
            TextColumn("{task.description}"),
            BarColumn(),
            MofNCompleteColumn(),
            TaskProgressColumn(),
            TextColumn("{task.fields[status]}"),
            TimeElapsedColumn(),
            TimeRemainingColumn(),
            console=console,
        )
        self._lock = threading.Lock()
        self._bars: dict[str, TaskID] = {}
        self._done: dict[str, int] = {}
        self._planned: dict[str, int] = {}
        self._finished: set[str] = set()
        self._total: TaskID | None = None

    def __enter__(self) -> ProgressBars:
        self._progress.start()
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc: BaseException | None,
        traceback: TracebackType | None,
    ) -> None:
        self._progress.stop()

    def start(self, tasks: Sequence[CubeTask]) -> None:
        with self._lock:
            self._planned = {task.label: task.frames for task in tasks}
            self._total = self._progress.add_task(
                TOTAL, total=sum(self._planned.values()), status=f"{len(tasks)} cubes"
            )

    def update(self, label: str, done: int, total: int, z: float) -> None:
        with self._lock:
            if label in self._finished:
                return  # late event of a cube that has already ended
            if label not in self._bars:
                self._bars[label] = self._progress.add_task(label, total=total, status="")
            status = f"z={z:.2f}" if done else "initial conditions"
            self._progress.update(self._bars[label], completed=done, total=total, status=status)
            self._advance_total(done - self._done.get(label, 0))
            self._done[label] = done

    def finish(self, outcome: CubeOutcome) -> None:
        with self._lock:
            label = outcome.label
            self._finished.add(label)
            # frames never fitted (failed cube) still count, so that the total bar completes
            self._advance_total(self._planned.get(label, 0) - self._done.get(label, 0))
            self._done[label] = self._planned.get(label, 0)
            if label in self._bars:
                self._progress.remove_task(self._bars.pop(label))

    def _advance_total(self, frames: int) -> None:
        if self._total is not None and frames > 0:
            self._progress.advance(self._total, frames)
