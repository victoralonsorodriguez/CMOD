"""Configuration of a whole pipeline (``cmod run``): the stages to run and the settings of each.

A pipeline file has a ``run`` section with the settings every stage shares (:class:`RunSection`)
and one section per stage, named like the stage directories of a run, each holding the
settings of that stage (the same as a file of ``cmod fit``, ``cmod synthetic`` or
``cmod recover``), or the path of such a file, relative to the pipeline file::

    stages: [A, B, C]
    run: {name: ngc307_all, galaxies: [NGC307], workers: 10, csv: true}
    A_fit: {psf: {path: psf.fits}}
    B_synthetic: ../B_synthetic/all_filters.yaml
    C_recovery: {start: moments, workers: 4}     # a stage section wins over run

A missing section means the defaults of that stage. Several files are layered in order, then
the overrides (``--set A_fit.ellipse.sma=40`` or ``run.workers=4``).

The command of one stage (``cmod fit``, ``cmod synthetic``, ``cmod recover``) takes pipeline
files too: it uses their ``run`` section and its own section (:func:`stage_settings`).
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from cmod.config import (
    ConfigError,
    Program,
    RunConfig,
    load_model,
    merge_settings,
    read_yaml,
)
from cmod.recover_run import RecoverConfig
from cmod.stages import STAGE_DIRS, STAGES, Stage
from cmod.synthetic_run import SyntheticConfig

__all__ = ["PipelineConfig", "RunSection", "load_pipeline_config", "stage_settings"]


class RunSection(BaseModel):
    """Settings of the ``run`` section, given once for every stage (null: not given)."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    name: str | None = None
    runs_dir: Path | None = None
    galaxies: list[str] | Literal["all"] | None = None
    filters: list[str] | Literal["all"] | None = None
    programs: list[Program] | None = None
    workers: int | None = None
    csv: bool | None = None
    keep_workdirs: bool | None = None
    plot: bool | None = None
    """Figures at the end of stages A and C (stage B has none)."""


class PipelineConfig(BaseModel):
    """Stages of ``cmod run`` and the configuration of each one."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    stages: list[Stage] = Field(default_factory=lambda: list(STAGES))
    """Stages to run, in order; each reads the previous one, so none may be skipped."""
    A_fit: RunConfig = Field(default_factory=RunConfig)
    B_synthetic: SyntheticConfig = Field(default_factory=SyntheticConfig)
    C_recovery: RecoverConfig = Field(default_factory=RecoverConfig)

    @field_validator("stages")
    @classmethod
    def _contiguous(cls, stages: list[Stage]) -> list[Stage]:
        index = sorted({STAGES.index(s) for s in stages})
        if not index:
            raise ValueError("no stage to run")
        if index != list(range(index[0], index[-1] + 1)):
            raise ValueError(f"stages {stages} skip one: each stage reads the previous one")
        return [STAGES[i] for i in index]


def _read_pipeline(path: Path) -> dict[str, Any]:
    """A pipeline file, with the sections given as a path replaced by that file."""
    data = read_yaml(path)
    for name in STAGE_DIRS.values():
        section = data.get(name)
        if isinstance(section, str):
            data[name] = read_yaml((path.parent / section).resolve())
        elif section is not None and not isinstance(section, Mapping):
            raise ConfigError(f"{path}: {name} must be settings or the path of a YAML file")
    return data


NOT_B = frozenset({"plot"})
"""Settings of the run section that stage B does not have."""

PIPELINE_KEYS = frozenset({"stages", "run", *STAGE_DIRS.values()})
"""Top-level keys of a pipeline file (a stage file has none of them)."""


def _shared(data: dict[str, Any]) -> dict[str, Any]:
    """The settings of the ``run`` section of ``data`` (removed from it), validated."""
    shared = load_model(RunSection, (), [data.pop("run", None) or {}])
    return shared.model_dump(mode="json", exclude_none=True)


def stage_settings(paths: Sequence[Path], stage: Stage) -> list[dict[str, Any]]:
    """The settings of ``stage`` in each file, in order: a stage file as it is, a pipeline
    file as its ``run`` section with its ``stage`` section over it (``stages`` is ignored).

    Raises:
        ConfigError: if a file cannot be read or its ``run`` section is not valid.
    """
    layers = []
    for path in paths:
        data = read_yaml(path)
        if PIPELINE_KEYS & set(data):
            data = _read_pipeline(path)
            shared = {k: v for k, v in _shared(data).items() if stage != "B" or k not in NOT_B}
            data = merge_settings(shared, data.get(STAGE_DIRS[stage]) or {})
        layers.append(data)
    return layers


def load_pipeline_config(
    paths: Sequence[Path] = (),
    overrides: Sequence[Mapping[str, Any]] = (),
    *,
    resume: bool = False,
) -> PipelineConfig:
    """Defaults, then each pipeline file, then each override; the ``run`` section goes under
    every stage section.

    Args:
        resume: for ``cmod run --resume``: stage A keeps the run's own settings, so an
            ``A_fit`` section is an error and ``run`` applies to stages B and C only.

    Raises:
        ConfigError: if a file cannot be read or the result is not valid.
    """
    data: dict[str, Any] = {}
    for layer in [*(_read_pipeline(path) for path in paths), *overrides]:
        data = merge_settings(data, layer)
    if resume and STAGE_DIRS["A"] in data:
        raise ConfigError(f"--resume uses the run's own stage A: no {STAGE_DIRS['A']} section")
    common = _shared(data)
    for stage, name in STAGE_DIRS.items():
        if not (resume and stage == "A"):
            shared = {k: v for k, v in common.items() if stage != "B" or k not in NOT_B}
            data[name] = merge_settings(shared, data.get(name) or {})
    return load_model(PipelineConfig, (), [data])
