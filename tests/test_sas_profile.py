from __future__ import annotations

import numpy as np
import pytest

from gui.models import SASProfile, SANSProfile
from gui.sas import IntensityScale, ScatteringTechnique


def _arrays():
    q=np.array([0.01,0.02,0.03]); i=np.array([1.0,0.8,0.6]); di=np.full(3,0.01); dq=np.full(3,0.0001)
    return q,i,di,dq


def test_legacy_profile_name_is_compatible_alias():
    assert SANSProfile is SASProfile
    item=SANSProfile('legacy',*_arrays())
    assert isinstance(item,SASProfile)
    assert item.technique is ScatteringTechnique.SANS
    assert item.intensity_scale is IntensityScale.ABSOLUTE


def test_saxs_profile_carries_probe_and_reduction_metadata():
    item=SASProfile('xray',*_arrays(),technique='SAXS',intensity_scale='Relative',sample_metadata={'formula':'SiO2'},contrast_metadata={'origin':'manual'},acquisition_metadata={'beamline':'test'},wavelength_a=1.0,xray_energy_kev=12.39842,source_provenance='synthetic',reduction_state='reduced_1d')
    assert item.technique is ScatteringTechnique.SAXS
    assert item.absolute_scale is False
    assert item.sample_metadata['formula']=='SiO2'
    assert item.xray_energy_kev==pytest.approx(12.39842)


def test_profile_rejects_malformed_arrays_and_probe_metadata():
    q,i,di,dq=_arrays()
    with pytest.raises(ValueError):
        SASProfile('bad',q,i[:-1],di,dq)
    with pytest.raises(ValueError):
        SASProfile('bad_energy',q,i,di,dq,technique='SANS',xray_energy_kev=12.0)
