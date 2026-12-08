"""Reference values: gasabs reproduces radcalnet_oc 5e5d1da (scripts/make_reference.py), and the tables match the
checksums of the registry."""
import sys
from pathlib import Path

import numpy as np
import pytest
import xarray as xr

import gasabs

HERE = Path(__file__).parent
REFERENCES = sorted((HERE / 'reference').glob('reference_radcalnet_oc_*.nc'))
sys.path.insert(0, str(HERE.parent / 'scripts'))


def test_registry():
    reg = gasabs.registry()
    names = {p.name for p in gasabs.files.DATA.iterdir() if p.name.endswith(('.nc', '.csv'))}
    assert set(reg) == names
    assert all(gasabs.verify().values())


@pytest.fixture(scope='module')
def computed():
    from make_reference import compute
    return compute('gasabs')


@pytest.mark.parametrize('ref_file', REFERENCES, ids=[p.stem for p in REFERENCES])
def test_reference(ref_file, computed):
    with xr.open_dataset(ref_file) as ref:
        ref = ref.load()
    assert set(ref.data_vars) <= set(computed.data_vars)
    for v in ref.data_vars:
        np.testing.assert_allclose(computed[v].values, ref[v].values, rtol=1e-12, atol=1e-15, err_msg=v)
