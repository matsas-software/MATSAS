from __future__ import annotations

import numpy as np

from gui.gui import SANSApplication
from gui.models import SASProfile
from gui.sas import SASContext, ScatteringTechnique


def test_sas_profile_record_round_trip_preserves_probe_metadata():
    app=SANSApplication(); app.withdraw()
    q=np.array([0.01,0.02,0.03])
    item=SASProfile('xray',q,np.array([1.0,0.8,0.6]),np.full(3,0.01),np.full(3,0.0001),technique='SAXS',intensity_scale='Relative',sample_metadata={'formula':'SiO2'},contrast_metadata={'origin':'manual'},acquisition_metadata={'instrument':'synthetic'},wavelength_a=1.0,xray_energy_kev=12.39842,source_provenance='fixture',reduction_state='reduced_1d')
    arrays={}; record=app._profile_record(item,'x',arrays)
    restored=app._record_profile(record,arrays)
    assert restored.technique is ScatteringTechnique.SAXS
    assert restored.intensity_scale.value=='Relative'
    assert restored.sample_metadata=={'formula':'SiO2'}
    assert restored.xray_energy_kev==12.39842
    app.destroy()


def test_legacy_record_defaults_to_sans_absolute():
    app=SANSApplication(); app.withdraw(); q=np.array([0.01,0.02,0.03]); arrays={'x_q':q,'x_i':np.ones(3),'x_di':np.ones(3)*0.01,'x_dq':np.ones(3)*0.001}
    restored=app._record_profile({'prefix':'x','name':'legacy'},arrays)
    assert restored.technique is ScatteringTechnique.SANS
    assert restored.absolute_scale is True
    app.destroy()
