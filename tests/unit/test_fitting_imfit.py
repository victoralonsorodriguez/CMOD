"""Unit tests for cmod.fitting.imfit (no IMFIT binary needed)."""

from __future__ import annotations

import stat
import sys
from dataclasses import replace
from pathlib import Path

import pytest

from cmod.fitting import CentreConstraint, FitError, SersicModel, imfit
from cmod.initial_conditions import manual_guess
from cmod.isophotes import CentralPeak

MODEL = SersicModel(
    x=176, y=158, r_e=37.339, n=1.245, pa_deg=125.95, i_e=100.552, ellipticity=0.153
)

BESTFIT = """\
# Best-fit model results for imfit 1.9.0 (OpenMP-enabled)
# Results of fit:
#   Best-fit value: 67790.845529
#   Reduced value: 0.627037
#   AIC: 67804.846565

X0		176.6928 # +/- 0.0120
Y0		159.0000 # +/- 0.0000
FUNCTION Sersic
PA		-12.5 # +/- 0.15911	deg (CCW from +y axis)
ell		0.16616 # +/- 0.00083679
n		2.53845 # +/- 0.0047578
I_e		25.3328 # +/- 0.10489	counts/pixel
r_e		96.0159 # +/- 0.24025	pixels
"""


def test_config_text_writes_values_and_limits() -> None:
    assert imfit.config_text("M84", MODEL).splitlines() == [
        "# Configuration file for the galaxy M84",
        "X0    176    175,177",
        "Y0    158    157,159",
        "FUNCTION Sersic",
        "PA    125.95    0,180",
        "ell    0.153    0.05,0.95",
        "n    1.245    0.6,6",
        "I_e    100.552    1,150.552",
        "r_e    37.339    0,200",
    ]


def test_inout_limits_differ_only_in_pa_and_r_e() -> None:
    lines = imfit.config_text("M84", MODEL, imfit.INOUT_LIMITS).splitlines()
    assert lines[4] == "PA    125.95    1,179"
    assert lines[8] == "r_e    37.339    1,200"


def test_config_text_needs_the_imfit_parametrisation() -> None:
    with pytest.raises(ValueError, match="I_e"):
        imfit.config_text("M84", SersicModel(x=1, y=1, r_e=1, n=1, pa_deg=0, magnitude=9))


def test_inout_start_applies_the_2025_guards() -> None:
    low = SersicModel(x=1, y=1, r_e=0.5, n=1, pa_deg=0.7, i_e=0.9, ellipticity=0.1)
    start = imfit.inout_start(low)
    assert (start.r_e, start.pa_deg, start.i_e) == (2, 2, pytest.approx(20.9))
    assert imfit.inout_start(MODEL) == MODEL


def test_inout_start_keeps_a_pa_on_the_upper_limit_inside_the_window() -> None:
    # NGC3393 F070W: the z=0 fit ended on PA = 180 and every z > 0 frame failed
    # (initial PA outside [1, 179]).
    high = replace(MODEL, pa_deg=180)
    start = imfit.inout_start(high)
    assert start.pa_deg == 178
    lo, hi = imfit.INOUT_LIMITS.pa_deg
    assert lo < start.pa_deg < hi
    assert imfit.inout_start(replace(MODEL, pa_deg=178.9)).pa_deg == pytest.approx(178.9)


def test_command_uses_the_2025_options() -> None:
    cmd = imfit.command(
        "imfit", "f.fits", "c.txt", imfit.ImfitSetup(psf="p.fits"), "m.fits", "r.fits"
    )
    assert cmd == [
        "imfit",
        "f.fits",
        "-c",
        "c.txt",
        "--gain",
        "4.76",
        "--readnoise",
        "5.0625",
        "--sky",
        "100",
        "--psf",
        "p.fits",
        "--save-model",
        "m.fits",
        "--save-residual",
        "r.fits",
    ]


def test_parse_bestfit_reads_values_errors_and_negative_numbers() -> None:
    result = imfit.parse_bestfit(BESTFIT)
    assert result.model == SersicModel(
        x=176.6928, y=159.0, r_e=96.0159, n=2.53845, pa_deg=-12.5, i_e=25.3328, ellipticity=0.16616
    )
    assert result.errors["r_e"] == 0.24025
    assert (result.chi2, result.chi2_nu) == (67790.845529, 0.627037)


def test_parse_bestfit_rejects_incomplete_files() -> None:
    with pytest.raises(ValueError, match="r_e"):
        imfit.parse_bestfit(BESTFIT.replace("r_e\t\t96.0159 # +/- 0.24025\tpixels\n", ""))
    with pytest.raises(ValueError, match="statistics"):
        imfit.parse_bestfit(BESTFIT.replace("Reduced value", "Something"))


def _fake_tool(tmp_path: Path, body: str) -> str:
    path = tmp_path / "fake_imfit"
    path.write_text(f"#!{sys.executable}\nimport sys, pathlib\n{body}\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


def test_run_imfit_parses_the_bestfit_file(tmp_path: Path) -> None:
    tool = _fake_tool(tmp_path, f"pathlib.Path('{imfit.BESTFIT_NAME}').write_text({BESTFIT!r})")
    result = imfit.run_imfit(
        tmp_path, "f.fits", "c.txt", imfit.ImfitSetup(psf="p"), executable=tool
    )
    assert result.model.r_e == 96.0159


def test_run_imfit_reports_failures(tmp_path: Path) -> None:
    setup = imfit.ImfitSetup(psf="p")
    with pytest.raises(FitError, match="status 2"):
        imfit.run_imfit(tmp_path, "f", "c", setup, executable=_fake_tool(tmp_path, "sys.exit(2)"))
    with pytest.raises(FitError, match="no best-fit"):
        imfit.run_imfit(tmp_path, "f", "c", setup, executable=_fake_tool(tmp_path, "pass"))
    with pytest.raises(FitError, match="not found"):
        imfit.run_imfit(tmp_path, "f", "c", setup, executable="no-such-imfit")


def test_first_model_writes_the_peak_in_fits_pixels() -> None:
    backend = imfit.ImfitBackend(galaxy="M84")
    guess = manual_guess(r_e=36.7, n=1.2, axis_ratio=0.85, pa_deg=-54.0)
    model = backend.first_model(guess, CentralPeak(row=158, col=176, value=500.0), 1e4)
    assert (model.x, model.y) == (177.0, 159.0)
    text = imfit.config_text("M84", model, backend.first_limits)
    assert "X0    177    176,178" in text
    assert "Y0    159    158,160" in text


def test_config_text_centre_modes() -> None:
    anchored = imfit.config_text("M84", MODEL, None, CentreConstraint("anchored", (176.5, 158.5)))
    assert anchored.splitlines()[1:3] == ["X0    176    175.5,177.5", "Y0    158    157.5,159.5"]
    free = imfit.config_text("M84", MODEL, None, CentreConstraint("free"))
    assert free.splitlines()[1:3] == ["X0    176", "Y0    158"]
    with pytest.raises(ValueError, match="outside the centre window"):
        imfit.config_text("M84", MODEL, None, CentreConstraint("anchored", (180.0, 158.0)))


def test_pa_window_around_the_start() -> None:
    limits = replace(imfit.INOUT_LIMITS, pa_half_width=90)
    text = imfit.config_text("NGC3393", replace(MODEL, pa_deg=180), limits)
    assert "PA    180    90,270\n" in text
    assert "PA    180    1,179\n" not in imfit.config_text("x", replace(MODEL, pa_deg=180))
    assert f"PA    {MODEL.pa_deg:g}    1,179" in imfit.config_text("x", MODEL, imfit.INOUT_LIMITS)


def test_no_pa_guard_with_a_pa_window() -> None:
    near_zero = replace(MODEL, pa_deg=0.5)
    windowed = imfit.ImfitBackend(
        galaxy="x", inout_limits=replace(imfit.INOUT_LIMITS, pa_half_width=90)
    )
    assert windowed.next_model(near_zero).pa_deg == 0.5
    assert windowed.next_model(replace(MODEL, pa_deg=185)).pa_deg == 185
    assert imfit.ImfitBackend(galaxy="x").next_model(near_zero).pa_deg == 2


def test_command_limits_the_threads_only_when_asked() -> None:
    default = imfit.command("imfit", "f", "c", imfit.ImfitSetup(psf="p"), "m", "r")
    assert "--max-threads" not in default  # the 2025 command
    one = imfit.command("imfit", "f", "c", imfit.ImfitSetup(psf="p", max_threads=1), "m", "r")
    assert one[-2:] == ["--max-threads", "1"]


def test_parameter_bounds_are_those_of_the_config_file() -> None:
    from cmod.fitting.base import CentreConstraint
    from cmod.fitting.imfit import ImfitLimits, config_text, parameter_bounds

    start = SersicModel(x=100.0, y=90.0, r_e=20, n=2, pa_deg=40, i_e=5.0, ellipticity=0.3)
    limits = ImfitLimits(pa_half_width=90)
    centre = CentreConstraint("anchored", (100.5, 90.5))
    bounds = parameter_bounds(start, limits, centre)
    assert bounds["x"] == (99.5, 101.5) and bounds["pa_deg"] == (-50, 130)
    assert bounds["i_e"] == (1.0, 55.0)
    text = config_text("g", start, limits, centre)
    assert "X0    100    99.5,101.5" in text and "PA    40    -50,130" in text
