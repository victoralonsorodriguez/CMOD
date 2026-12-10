"""Unit tests for cmod.fitting.base and cmod.fitting.galfit (no GALFIT binary needed)."""

from __future__ import annotations

import os
import re
import stat
import sys
from pathlib import Path

import pytest
from astropy.io import fits

from cmod.fitting import CentreConstraint, FitError, SersicModel, galfit
from cmod.fitting.base import format_number
from cmod.initial_conditions import manual_guess
from cmod.isophotes import CentralPeak

MODEL = SersicModel(
    x=176, y=158, magnitude=8.93, r_e=36.728, n=1.234, axis_ratio=0.845, pa_deg=-54.05
)
SETUP = galfit.GalfitSetup(
    shape=(318, 340), zeropoint=25, pixel_scale=0.2, psf="psf.fits", constraints="c.txt"
)


def _fake_tool(tmp_path: Path, body: str) -> str:
    """Executable Python script standing in for GALFIT."""
    path = tmp_path / "fake_galfit"
    path.write_text(f"#!{sys.executable}\nimport sys, time\n{body}\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


@pytest.mark.parametrize(
    ("value", "text"),
    [(176, "176"), (159.0, "159"), (36.728, "36.728"), (0.1 + 0.2, "0.30000000000000004")],
)
def test_format_number_is_exact(value: float, text: str) -> None:
    assert format_number(value) == text
    assert float(format_number(value)) == value


def test_constraints_text_defaults_are_the_2025_file() -> None:
    lines = galfit.constraints_text().splitlines()
    assert lines[2:] == [
        "1 n 0.6 to 6 #polis email correction ",
        "1 re 1 to 2000  ",
        "1 mag -1.0 1.0  ",
        "1 x -1.0 1.0  ",
        "1 y -1.0 1.0  ",
        "1 q 0 to 1 ",
        "1 pa -90.0 to 90.0",
    ]
    custom = galfit.constraints_text(galfit.GalfitConstraints(centre_offset=(-3.0, 3.0)))
    assert "1 x -3.0 3.0  " in custom.splitlines()


def test_feedme_text_has_the_image_and_model_lines() -> None:
    text = galfit.feedme_text("frame.fits", "out.fits", SETUP, MODEL)
    lines = text.splitlines()
    assert " A) frame.fits # Input Data image (FITS file))" in lines
    assert " H) 1\t\t340 1\t\t318 # Image region to fit (xmin xmax ymin ymax)" in lines
    assert " J) 25 # Magnitude photometric zeropoint" in lines
    assert " 1) 176 158 1 1 #  Position centre x, y" in lines
    assert "10) -54.05     1          #  Position angle (PA) [deg: Up=0, Left=90]" in lines


def test_feedme_text_needs_a_magnitude() -> None:
    with pytest.raises(ValueError, match="magnitude"):
        galfit.feedme_text(
            "a", "b", SETUP, SersicModel(x=1, y=1, r_e=1, n=1, axis_ratio=1, pa_deg=0)
        )


def _header(**overrides: str) -> fits.Header:
    cards = {
        "1_XC": "176.7824 +/- 0.0062",
        "1_YC": "159.0000 +/- 0.0053",
        "1_MAG": "8.6825 +/- 0.0013",
        "1_RE": "87.9214 +/- 0.1553",
        "1_N": "2.3669 +/- 0.0026",
        "1_AR": "0.8328 +/- 0.0005",
        "1_PA": "-53.7197 +/- 0.1202",
        "CHISQ": 25855.24,
        "CHI2NU": 0.2391502,
        "FLAGS": "H-3 A-4",
    }
    cards.update(overrides)
    header = fits.Header()
    for key, value in cards.items():
        header[key] = value
    return header


def test_parse_header_reads_values_errors_and_flags() -> None:
    result = galfit.parse_header(_header())
    assert result.model == SersicModel(
        x=176.7824,
        y=159.0,
        magnitude=8.6825,
        r_e=87.9214,
        n=2.3669,
        axis_ratio=0.8328,
        pa_deg=-53.7197,
    )
    assert result.errors["pa_deg"] == 0.1202
    assert result.chi2_nu == 0.2391502
    assert result.flags == ("H-3", "A-4")
    assert result.suspect == frozenset()


def test_parse_header_keeps_values_flagged_with_stars() -> None:
    result = galfit.parse_header(_header(**{"1_N": "*6.0000* +/- *0.0000*"}))
    assert result.model.n == 6.0
    assert result.suspect == {"n"}


def test_parse_header_rejects_missing_or_malformed_keys() -> None:
    header = _header()
    del header["1_RE"]
    with pytest.raises(ValueError, match="1_RE"):
        galfit.parse_header(header)
    with pytest.raises(ValueError, match="unexpected"):
        galfit.parse_header(_header(**{"1_N": "2.3"}))


def test_run_galfit_reports_a_failing_program(tmp_path: Path) -> None:
    tool = _fake_tool(tmp_path, "print('boom'); sys.exit(3)")
    with pytest.raises(FitError, match="status 3"):
        galfit.run_galfit(tmp_path, "fit.feedme", "out.fits", executable=tool)
    assert (tmp_path / "galfit.stdout").read_text().strip() == "boom"


def test_run_galfit_reports_a_missing_output(tmp_path: Path) -> None:
    tool = _fake_tool(tmp_path, "pass")
    with pytest.raises(FitError, match="no output image"):
        galfit.run_galfit(tmp_path, "fit.feedme", "out.fits", executable=tool)


def test_run_galfit_times_out(tmp_path: Path) -> None:
    tool = _fake_tool(tmp_path, "time.sleep(5)")
    with pytest.raises(FitError, match="timed out"):
        galfit.run_galfit(tmp_path, "fit.feedme", "out.fits", timeout=0.2, executable=tool)


def test_run_galfit_parses_the_output_header(tmp_path: Path) -> None:
    out = tmp_path / "expected.fits"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(), fits.ImageHDU(header=_header())]).writeto(out)
    tool = _fake_tool(tmp_path, f"import shutil; shutil.copy({os.fspath(out)!r}, 'out.fits')")
    result = galfit.run_galfit(tmp_path, "fit.feedme", "out.fits", executable=tool)
    assert result.model.r_e == 87.9214


def test_run_galfit_needs_the_executable_and_a_sane_timeout(tmp_path: Path) -> None:
    with pytest.raises(FitError, match="not found"):
        galfit.run_galfit(tmp_path, "f", "o", executable="no-such-galfit")
    with pytest.raises(ValueError, match="timeout"):
        galfit.run_galfit(tmp_path, "f", "o", timeout=0, executable=sys.executable)


def test_first_model_writes_the_peak_in_fits_pixels() -> None:
    backend = galfit.GalfitBackend(zeropoint=25, pixel_scale=0.2)
    guess = manual_guess(r_e=36.7, n=1.2, axis_ratio=0.85, pa_deg=-54.0)
    model = backend.first_model(guess, CentralPeak(row=158, col=176, value=500.0), 1e4)
    assert (model.x, model.y) == (177.0, 159.0)
    assert " 1) 177 159 1 1 " in galfit.feedme_text("in.fits", "out.fits", SETUP, model)


def test_sersic_model_str_is_aligned_and_shows_the_parametrisation_in_use() -> None:
    galfit_text = str(MODEL)
    assert galfit_text == (
        "x= 176.00 y= 158.00 R_e=  36.728 n= 1.234 PA= -54.05 mag=   8.930   q=   0.845"
    )
    imfit_model = SersicModel(x=176.5, y=159, r_e=30, n=1, pa_deg=120, i_e=60.5, ellipticity=0.2)
    imfit_text = str(imfit_model)
    assert imfit_text == (
        "x= 176.50 y= 159.00 R_e=  30.000 n= 1.000 PA= 120.00 I_e=  60.500 ell=   0.200"
    )
    assert [m.start() for m in re.finditer("=", galfit_text)] == [
        m.start() for m in re.finditer("=", imfit_text)
    ]  # same columns for both programs


def test_constraints_text_centre_modes() -> None:
    anchored = galfit.constraints_text(None, CentreConstraint("anchored", (168.0, 153.0)))
    lines = anchored.splitlines()
    assert "1 x 167.0 to 169.0  " in lines
    assert "1 y 152.0 to 154.0  " in lines
    free = galfit.constraints_text(None, CentreConstraint("free")).splitlines()
    assert not [line for line in free if line.startswith(("1 x", "1 y"))]
    assert "1 n 0.6 to 6 #polis email correction " in free  # the rest is unchanged


def test_parameter_bounds_follow_the_constraints_file() -> None:
    from cmod.fitting.base import CentreConstraint
    from cmod.fitting.galfit import parameter_bounds

    start = SersicModel(x=100.5, y=90.0, r_e=20, n=2, pa_deg=10, magnitude=12.0, axis_ratio=0.5)
    chained = parameter_bounds(start)
    assert chained["x"] == (99.5, 101.5) and chained["magnitude"] == (11.0, 13.0)
    assert chained["n"] == (0.6, 6) and chained["pa_deg"] == (-90.0, 90.0)
    anchored = parameter_bounds(start, centre=CentreConstraint("anchored", (177.0, 159.0)))
    assert anchored["x"] == (176.0, 178.0) and anchored["y"] == (158.0, 160.0)
    assert "x" not in parameter_bounds(start, centre=CentreConstraint("free"))
