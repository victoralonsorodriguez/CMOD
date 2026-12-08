"""Run infrastructure shared by the commands: run directory, manifest, logs, workers, progress.

A command plans a list of independent tasks and gives :func:`execute` a function that runs
one of them. With ``workers > 1`` the tasks run in a pool of spawned processes; their log
records and progress events go back to the parent through queues. Whatever the number of
workers, the records of a task also go to the task's own log file (DEBUG), and the run log
(``cmod.log``, INFO, see :func:`run_logging`) receives those of every task.
"""

from __future__ import annotations

import json
import logging
import logging.handlers
import multiprocessing
import sys
import threading
from collections.abc import Callable, Iterator, Mapping, Sequence
from concurrent.futures import Future, ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from datetime import UTC, datetime
from functools import partial
from pathlib import Path
from typing import Any, Protocol

import cmod
from cmod.provenance import environment, git_state

__all__ = [
    "LOGS",
    "LOG_FORMAT",
    "Manifest",
    "ProgressCallback",
    "RunProgress",
    "Task",
    "TaskOutcome",
    "announce_stage",
    "create_run_dir",
    "execute",
    "log_task_failure",
    "manifest_header",
    "run_logging",
    "task_logging",
    "utc_now",
]

logger = logging.getLogger(__name__)

LOGS = "logs"
"""Run subdirectory with the full (DEBUG) log of every task."""

LOG_FORMAT = "%(asctime)s %(levelname)-7s %(processName)s %(name)s: %(message)s"

ProgressCallback = Callable[[int, int, float], None]
"""Called by a task as ``(done, total, z)``: ``done`` of its ``total`` steps, the last at z."""


class Task(Protocol):
    """What :func:`execute` needs from a task (frozen dataclasses fit)."""

    @property
    def label(self) -> str:
        """Short name in the logs and on the progress bars, unique within a run."""
        ...

    @property
    def frames(self) -> int:
        """Number of steps the task reports through its progress callback."""
        ...

    @property
    def log(self) -> Path:
        """The task's own log file."""
        ...


class TaskOutcome(Protocol):
    """What :func:`execute` and the progress bars need from the result of a task."""

    @property
    def label(self) -> str: ...


class RunProgress(Protocol):
    """Receiver of the progress of a run (e.g. progress bars); called in the main process."""

    def stage(self, name: str, title: str) -> None:
        """Stage ``name`` (A, B, C) starts: a heading before its tasks."""

    def start(self, tasks: Sequence[Task]) -> None:
        """The run starts with these tasks (``Task.frames`` steps each)."""

    def update(self, label: str, done: int, total: int, z: float) -> None:
        """Task ``label`` has done ``done`` of its ``total`` steps (the last one at ``z``)."""

    def finish(self, outcome: TaskOutcome) -> None:
        """A task has ended (updates may still arrive afterwards; ignore them)."""


def create_run_dir(runs_dir: Path, name: str, now: datetime | None = None) -> Path:
    """New ``<runs_dir>/<YYYYmmdd_HHMMSS>_<name>`` directory.

    Raises:
        FileExistsError: if it already exists (runs are never overwritten).
    """
    stamp = (now or datetime.now()).strftime("%Y%m%d_%H%M%S")
    run_dir = runs_dir / f"{stamp}_{name}"
    run_dir.mkdir(parents=True, exist_ok=False)
    return run_dir


def utc_now() -> str:
    """Current UTC time, ISO 8601 to the second."""
    return datetime.now(tz=UTC).isoformat(timespec="seconds")


class Manifest:
    """``manifest.json`` of a run, rewritten atomically whenever something changes."""

    def __init__(self, path: Path, content: dict[str, Any]) -> None:
        self.path = path
        self.content = content
        self.write()

    def update(self, **changes: Any) -> None:
        self.content.update(changes)
        self.write()

    def write(self) -> None:
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.content, indent=2, default=str) + "\n")
        tmp.replace(self.path)


def manifest_header(
    argv: Sequence[str] | None, executables: Mapping[str, Sequence[str]]
) -> dict[str, Any]:
    """Common first keys of a manifest: code version and commit, command, times, status, and
    environment (``executables``: program -> command that prints its version)."""
    commit, dirty = git_state()
    if dirty:
        logger.warning("the code has uncommitted changes (git_dirty in the manifest)")
    return {
        "cmod_version": cmod.__version__,
        "git_commit": commit,
        "git_dirty": dirty,
        "command": list(argv if argv is not None else sys.argv),
        "started_utc": utc_now(),
        "finished_utc": None,
        "status": "running",
        "environment": environment(executables),
    }


def _file_handler(path: Path, level: int) -> logging.FileHandler:
    path.parent.mkdir(parents=True, exist_ok=True)
    handler = logging.FileHandler(path, encoding="utf-8")
    handler.setLevel(level)
    handler.setFormatter(logging.Formatter(LOG_FORMAT))
    return handler


@contextmanager
def run_logging(run_dir: Path) -> Iterator[None]:
    """Send INFO records to ``run_dir/cmod.log`` and capture the library warnings.

    The warnings go to the task logs only (they are noise in the run log).
    """
    root = logging.getLogger()
    handler = _file_handler(run_dir / "cmod.log", logging.INFO)
    handler.addFilter(lambda record: record.name != "py.warnings")
    previous_level = root.level
    root.addHandler(handler)
    root.setLevel(logging.DEBUG)
    logging.captureWarnings(True)
    try:
        yield
    finally:
        logging.captureWarnings(False)
        root.removeHandler(handler)
        root.setLevel(previous_level)
        handler.close()


def announce_stage(progress: RunProgress | None, name: str, title: str) -> None:
    """Mark the start of a stage: a heading on the terminal, a line in the log.

    With progress bars the line is kept out of the console (``progress`` record: the bars draw
    the heading); without them (not a terminal) it is the heading.
    """
    logger.info("stage %s: %s", name, title, extra={"progress": progress is not None})
    if progress is not None:
        progress.stage(name, title)


def log_task_failure(
    task_logger: logging.Logger, label: str, exc: BaseException, log: Path
) -> None:
    """Report a failed task in one line; the traceback goes only to the task's log (DEBUG).

    The console and ``cmod.log`` (INFO) get ``<label>: failed: <Error>: <message> (traceback
    in <stage>/logs/<task>.log)``. Call it from the ``except`` block.
    """
    task_logger.error("%s: failed: %s: %s (traceback in %s)", label, type(exc).__name__, exc,
                      "/".join(log.parts[-3:]))  # fmt: skip
    task_logger.debug("%s: traceback", label, exc_info=exc)


@contextmanager
def task_logging(path: Path) -> Iterator[None]:
    """Also send every record of this process to ``path`` (DEBUG) while a task runs.

    A process runs one task at a time, so the file holds that task's records only.
    """
    root = logging.getLogger()
    handler = _file_handler(path, logging.DEBUG)
    root.addHandler(handler)
    try:
        yield
    finally:
        root.removeHandler(handler)
        handler.close()


def _call[TaskT: Task, OutcomeT: TaskOutcome](
    fn: Callable[[TaskT, ProgressCallback | None], OutcomeT],
    task: TaskT,
    on_progress: ProgressCallback | None,
) -> OutcomeT:
    with task_logging(task.log):
        return fn(task, on_progress)


_progress_queue: Any = None
"""In a worker process: queue of the progress events sent to the parent (or None)."""


def _init_worker(queue: Any, level: int, progress_queue: Any) -> None:
    """Worker processes send every log record and progress event to the parent."""
    global _progress_queue
    root = logging.getLogger()
    root.handlers = [logging.handlers.QueueHandler(queue)]
    root.setLevel(level)
    logging.captureWarnings(True)
    _progress_queue = progress_queue


def _send_progress(label: str, done: int, total: int, z: float) -> None:
    _progress_queue.put((label, done, total, z))


def _run_in_worker[TaskT: Task, OutcomeT: TaskOutcome](
    fn: Callable[[TaskT, ProgressCallback | None], OutcomeT], task: TaskT
) -> OutcomeT:
    on_progress = None if _progress_queue is None else partial(_send_progress, task.label)
    return _call(fn, task, on_progress)


def _forward_progress(queue: Any, progress: RunProgress) -> None:
    """Parent thread: pass the workers' progress events on until ``None`` arrives."""
    while (event := queue.get()) is not None:
        progress.update(*event)


def execute[TaskT: Task, OutcomeT: TaskOutcome](
    tasks: Sequence[TaskT],
    fn: Callable[[TaskT, ProgressCallback | None], OutcomeT],
    workers: int,
    on_done: Callable[[OutcomeT], None],
    progress: RunProgress | None = None,
) -> None:
    """Run ``fn(task, on_progress)`` for every task; ``on_done`` gets each outcome as it ends.

    With ``workers > 1`` (and more than one task) the tasks run in spawned processes, so
    ``fn``, the tasks and the outcomes must be picklable (``fn`` a module-level function or
    a ``functools.partial`` of one). ``fn`` should not raise for a failing task: an exception
    stops the run.
    """
    if progress is not None:
        progress.start(tasks)
    if workers == 1 or len(tasks) <= 1:
        for task in tasks:
            on_progress = None if progress is None else partial(progress.update, task.label)
            on_done(_call(fn, task, on_progress))
        return
    context = multiprocessing.get_context("spawn")
    queue = context.Queue()
    listener = logging.handlers.QueueListener(
        queue, *logging.getLogger().handlers, respect_handler_level=True
    )
    progress_queue = forwarder = None
    if progress is not None:
        progress_queue = context.Queue()
        forwarder = threading.Thread(
            target=_forward_progress, args=(progress_queue, progress), daemon=True
        )
        forwarder.start()
    listener.start()
    try:
        with ProcessPoolExecutor(
            max_workers=min(workers, len(tasks)),
            mp_context=context,
            initializer=_init_worker,
            initargs=(queue, logging.DEBUG, progress_queue),
        ) as pool:
            futures: dict[Future[OutcomeT], TaskT] = {
                pool.submit(_run_in_worker, fn, task): task for task in tasks
            }
            try:
                for future in as_completed(futures):
                    on_done(future.result())
            except BaseException:
                pool.shutdown(wait=False, cancel_futures=True)
                raise
    finally:
        listener.stop()
        if progress_queue is not None and forwarder is not None:
            progress_queue.put(None)
            forwarder.join(timeout=5)
