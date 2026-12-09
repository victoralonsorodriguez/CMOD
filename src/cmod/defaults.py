"""Default settings of each stage as YAML, for reference (``cmod config --defaults --stage S``).

The defaults live in the models: :class:`cmod.config.RunConfig` (stage A, ``cmod fit``),
:class:`cmod.synthetic_run.SyntheticConfig` (stage B, ``cmod synthetic``) and
:class:`cmod.recover_run.RecoverConfig` (stage C, ``cmod recover``).
``configs/defaults/A_fit.yaml``, ``B_synthetic.yaml`` and ``C_recovery.yaml`` are copies of this
output, kept in sync by a test.
"""

from __future__ import annotations

from pydantic import BaseModel

from cmod.config import RunConfig, dump_config
from cmod.stages import STAGE_DIRS, STAGES, Stage

__all__ = ["stage_defaults", "stage_model"]

_TITLES = {
    "A": "Stage A (cmod fit): Sérsic fits of the MUSE cubes.",
    "B": "Stage B (cmod synthetic): truth tables and synthetic cubes from a stage-A run.",
    "C": "Stage C (cmod recover): refit of the synthetic cubes of a stage-B run.",
}


def stage_model(stage: Stage) -> type[BaseModel]:
    """Configuration model of one stage."""
    if stage == "A":
        return RunConfig
    if stage == "B":
        from cmod.synthetic_run import SyntheticConfig

        return SyntheticConfig
    if stage == "C":
        from cmod.recover_run import RecoverConfig

        return RecoverConfig
    raise ValueError(f"unknown stage {stage!r}; expected one of {', '.join(STAGES)}")


def stage_defaults(stage: Stage) -> str:
    """The defaults of one stage as YAML, with a header saying where they come from."""
    model = stage_model(stage)
    header = (
        f"# {_TITLES[stage]}\n# Every setting with its default.\n"
        f"# Generated: uv run cmod config --defaults --stage {stage}"
        f" > configs/defaults/{STAGE_DIRS[stage]}.yaml\n"
        f"# Do not edit: the defaults live in {model.__module__}.{model.__name__}; a run YAML\n"
        "# lists only what changes.\n"
    )
    return header + dump_config(model())
