"""Per-term interface (gasabs.TermTransmittance, hGRS): reference values of hGRS 2.1.0 and behaviour."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

import gasabs
from gasabs import GasCoupling, O2LineByLine, TermTransmittance, open_gas_lut

HERE = Path(__file__).parent
REFERENCES = sorted((HERE / 'reference').glob('reference_hgrs_*.nc'))
sys.path.insert(0, str(HERE.parent / 'scripts'))


@pytest.fixture(scope='module')
def gas_lut():
    return open_gas_lut()


@pytest.fixture(scope='module')
def computed():
    from make_reference_hgrs import compute
    return compute('gasabs')


@pytest.mark.parametrize('ref_file', REFERENCES, ids=[p.stem for p in REFERENCES])
def test_reference_hgrs(ref_file, computed):
    """hGRS 2.1.0 (hgrs.gas_coupling.GasTransmittance) reproduced: bit for bit on the machine of the reference, to
    1e-12 elsewhere (numpy's exp may differ by one unit in the last place with the CPU and the numpy build)."""
    with xr.open_dataset(ref_file) as ref:
        ref = ref.load()
    assert set(ref.data_vars) == set(computed.data_vars)
    for v in ref.data_vars:
        np.testing.assert_allclose(computed[v].values, ref[v].values, rtol=1e-12, atol=1e-15, err_msg=v)


def test_options(gas_lut):
    with pytest.raises(ValueError):
        TermTransmittance(gas_lut, 1., coupling='eta')
    with pytest.raises(ValueError):
        TermTransmittance(gas_lut, 1., o2_model='hitran')
    with pytest.raises(ValueError):
        TermTransmittance(gas_lut, 1., ppld_file=gasabs.GAS_COUPLING_ETA_FILE)
    cp = GasCoupling(gasabs.GAS_COUPLING_PPLD_FILE)
    assert TermTransmittance(gas_lut, 1., ppld_file=cp).ppld is cp


def test_o2b_only(gas_lut):
    wl = gas_lut.wl.values
    full, o2b = O2LineByLine(wl), O2LineByLine(wl, wl_max=730.)
    assert o2b.mask.sum() < full.mask.sum() and not o2b.mask[wl > 730].any()
    np.testing.assert_array_equal(o2b.mask[wl < 730], full.mask[wl < 730])
    tt = TermTransmittance(gas_lut, 1., o2_model='lbl_o2b')
    t = tt.total('dir', 2.5, 1013., 6.5e-3, 3e-6, 1e-2, 25.)
    # O2-A from REPTRAN: same as the reptran model there
    ref = TermTransmittance(gas_lut, 1., o2_model='reptran').total('dir', 2.5, 1013., 6.5e-3, 3e-6, 1e-2, 25.)
    a = (wl > 750) & (wl < 780)
    np.testing.assert_array_equal(t[a], ref[a])


def test_terms(gas_lut):
    tt = TermTransmittance(gas_lut, 1.)
    args = (2.5, 1013., 6.5e-3, 3e-6, 1e-2, 25.)
    t_dir, t_atm, t_w = (tt.total(term, *args) for term in ('dir', 'atm', 'w'))
    inside = tt.coupled_mask(tt.wl)
    np.testing.assert_array_equal(t_atm[~inside], t_dir[~inside])
    absorbing = inside & (t_dir < 0.9)
    assert (t_atm[absorbing] > t_dir[absorbing]).all()
    assert t_w[absorbing].mean() < t_dir[absorbing].mean()
    dec = TermTransmittance(gas_lut, 1., coupling='decoupled')
    np.testing.assert_array_equal(dec.total('atm', *args), t_dir)
    # half-open windows: the upper bound is outside (last window: no contiguous one above)
    lo, hi = tt.ppld.windows['H2O-940']
    assert not tt.coupled_mask([hi])[0] and tt.coupled_mask([lo])[0]


def test_coupling_row_cache():
    cp = GasCoupling(gasabs.GAS_COUPLING_PPLD_FILE)
    w = next(iter(cp.windows))
    assert cp.has('atm', w) and not cp.has('atm', 'nowhere')
    with pytest.raises(KeyError):
        cp.row('atm', 'nowhere')
    c0 = cp.row('atm', w).c0
    # a new table replaces the cached rows
    t = cp.table.copy()
    t.loc[(t.window == w) & (t.term == 'atm'), 'c0'] = 0.123
    cp.table = t
    assert cp.row('atm', w).c0 == 0.123 != c0
    dup = GasCoupling(pd.concat([cp.table, cp.table.iloc[:1]], ignore_index=True))
    with pytest.raises(KeyError):
        dup.row(dup.table.term.iloc[0], dup.table.window.iloc[0])


def test_table_file():
    assert gasabs.table_file('gas_coupling_ppld_fullrange_h2o700.csv') == gasabs.GAS_COUPLING_PPLD_FULLRANGE_FILE
    assert gasabs.table_file('gas_coupling_ppld_fullrange.csv') == gasabs.GAS_COUPLING_PPLD_FULLRANGE_V3_FILE
    with pytest.raises(KeyError):
        gasabs.table_file('nothing.csv')
    cp = GasCoupling(gasabs.GAS_COUPLING_PPLD_FULLRANGE_FILE)
    assert set(cp.table.form) == {'ppld'} and len(cp.windows) == 20
