"""The flux to magnitude step reads the calibration through ``calibration_of``."""

from __future__ import annotations

import pytest
from volightcurve import PhotCalError

from mikulasek_eb_tess.io import _magnitudes


class _StubLightCurve:
    """The part of ``VOLightCurve`` that ``_magnitudes`` calls, with a chosen calibration."""

    def __init__(self, calibration=None, error=None):
        """Store what ``calibration_of`` returns or raises.

        Args:
            calibration: Value returned by ``calibration_of``.
            error (Exception | None): Raised by ``calibration_of`` when given.
        """
        self._calibration = calibration
        self._error = error

    def get_flux_colnames(self):
        """Flux columns of the stub."""
        return ["flux"]

    def get_flux_error_colnames(self):
        """Flux-error columns of the stub."""
        return ["flux_err"]

    def conversion_problems(self, column):
        """No problems are reported by the stub."""
        return []

    def calibration_of(self, column):
        """Return or raise what the test chose."""
        if self._error is not None:
            raise self._error
        return self._calibration


def test_flux_column_without_a_calibration_fails_with_photcalerror():
    """A missing calibration is an explicit error, never a default."""
    with pytest.raises(PhotCalError, match="no PhotCal"):
        _magnitudes(_StubLightCurve(None), "flux", "flux_err")


def test_flux_column_with_several_calibrations_is_not_resolved_silently():
    """The ``ValueError`` of ``calibration_of`` reaches the caller."""
    error = ValueError("Column 'flux' has 2 calibrations")
    with pytest.raises(ValueError, match="2 calibrations"):
        _magnitudes(_StubLightCurve(error=error), "flux", "flux_err")
