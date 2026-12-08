"""Progress bars of a run on the terminal (rich), fed by :class:`cmod.runtime.RunProgress` events.

One bar per running task (removed when it ends) and one for every step of the run.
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
from rich.rule import Rule

if TYPE_CHECKING:
    from cmod.runtime import Task, TaskOutcome

__all__ = ["ProgressBars"]

TOTAL = "all frames"
"""Label of the overall bar before any stage is announced."""


class ProgressBars:
    """Live progress bars; use as a context manager around a run."""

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
        self._stage: str | None = None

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

    def stage(self, name: str, title: str) -> None:
        """Heading line above the bars; the overall bar of the stage is named after it."""
        with self._lock:
            self._stage = name
            self._progress.console.print(Rule(f"[bold]Stage {name}[/bold] · {title}", style="cyan"))

    def start(self, tasks: Sequence[Task]) -> None:
        with self._lock:
            self._planned = {task.label: task.frames for task in tasks}
            label = TOTAL if self._stage is None else f"stage {self._stage}"
            self._total = self._progress.add_task(
                label, total=sum(self._planned.values()), status=f"{len(tasks)} cubes"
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

    def finish(self, outcome: TaskOutcome) -> None:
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
