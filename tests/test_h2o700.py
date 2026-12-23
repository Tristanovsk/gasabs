'''Coupling tables with the window H2O-700 (698-712 nm): default tables, former ones kept.'''
import numpy as np
import pandas as pd
import pytest

import gasabs

PAIRS = [(gasabs.GAS_COUPLING_PPLD_V2_FILE, gasabs.GAS_COUPLING_PPLD_FILE),
         (gasabs.GAS_COUPLING_PPLD_FULLRANGE_V3_FILE, gasabs.GAS_COUPLING_PPLD_FULLRANGE_FILE)]
IDS = ['default', 'fullrange']


@pytest.fixture(scope='module')
def lut():
    return gasabs.open_gas_lut()


def transmittance(lut, file, term):
    g = gasabs.GaseousTransmittance(lut)
    g.pressure, g.air_mass, g.gas_tc['h2o'] = 1013., 2.8, 25.
    t = g.get_coupled_transmittance(2.8, term, aot550=0.1, coupling=gasabs.GasCoupling(file))
    return g.get_gaseous_transmittance().squeeze(), t.squeeze()


def test_default_tables(lut):
    assert gasabs.GAS_COUPLING_PPLD_FILE == gasabs.GAS_COUPLING_PPLD_H2O700_FILE
    assert gasabs.TermTransmittance(lut, 1.).ppld.windows['H2O-700'] == (698., 712.)


@pytest.mark.parametrize('former, new', PAIRS, ids=IDS)
def test_other_windows_unchanged(former, new):
    former, new = (pd.read_csv(f, comment='#') for f in (former, new))
    assert set(new.window) - set(former.window) == {'H2O-700'}
    pd.testing.assert_frame_equal(new[new.window != 'H2O-700'].reset_index(drop=True), former)


def test_same_rows_in_the_two_tables():
    a, b = (pd.read_csv(f, comment='#').query("window == 'H2O-700'").reset_index(drop=True) for _, f in PAIRS)
    assert len(a) == 3
    pd.testing.assert_frame_equal(a, b)


@pytest.mark.parametrize('term, sign', [('atm', 1), ('w', -1), ('Ed', -1)])
@pytest.mark.parametrize('former, new', PAIRS, ids=IDS)
def test_only_the_gap_changes(lut, former, new, term, sign):
    direct, old = transmittance(lut, former, term)
    _, new = transmittance(lut, new, term)
    wl = old.wl.values
    gap = (wl >= 698) & (wl <= 712)
    np.testing.assert_array_equal(new.values[~gap], old.values[~gap])
    if term != 'Ed':       # path reflectance: less absorption than the direct beam; water-leaving term: more
        assert sign * float((new - direct).values[gap].mean()) > 1e-3


@pytest.mark.parametrize('term', ['atm', 'w'])
def test_term_transmittance(lut, term):
    former, new = (gasabs.TermTransmittance(lut, 1., ppld_file=f).total(term, 2.8, 1013., 6.5e-3, 3e-6, 1e-2, 25., aot550=0.1)
                   for f in (gasabs.GAS_COUPLING_PPLD_V2_FILE, None))
    gap = (lut.wl.values >= 698) & (lut.wl.values <= 712)
    np.testing.assert_array_equal(np.asarray(new)[..., ~gap], np.asarray(former)[..., ~gap])
    assert np.abs(np.asarray(new) - np.asarray(former))[..., gap].max() > 1e-3
