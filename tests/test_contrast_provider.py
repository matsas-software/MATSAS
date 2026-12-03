import numpy as np
import pytest

from gui.contrast import ContrastProvider, ScatteringLengthDensity, squared_contrast_a4, squared_contrast_matrix_a4
from gui.sas import ScatteringTechnique


def test_manual_contrast_is_probe_aware_and_signed():
    for technique in (ScatteringTechnique.SANS, ScatteringTechnique.SAXS):
        result = ContrastProvider(technique).contrast(4.0, 6.0, source="reference")
        assert result.signed_1e6_a2 == pytest.approx(-2.0)
        assert result.squared_a4 == pytest.approx(4.0e-12)
        assert result.as_record()["technique"] == technique.value


def test_contrast_square_and_matrix_are_sign_consistent():
    assert squared_contrast_a4(4.0, 6.0) == squared_contrast_a4(6.0, 4.0)
    matrix = squared_contrast_matrix_a4((4.0, 6.0, 0.0))
    assert np.allclose(matrix, matrix.T)
    assert np.allclose(np.diag(matrix), 0.0)
    assert matrix[0, 1] == pytest.approx(4.0e-12)


def test_zero_contrast_and_invalid_metadata_are_explicit():
    assert squared_contrast_a4(4.0, 4.0) == 0.0
    with pytest.raises(ValueError):
        ScatteringLengthDensity(float("nan"), "SANS")
    with pytest.raises(ValueError):
        ContrastProvider("invalid")


def test_cross_probe_endpoints_are_rejected():
    from gui.contrast import ContrastResult
    with pytest.raises(ValueError):
        ContrastResult(ScatteringLengthDensity(1.0, "SANS"), ScatteringLengthDensity(2.0, "SAXS"))
