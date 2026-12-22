'''Coupling table with the window H2O-700 (698-712 nm).'''
import numpy as np
import pandas as pd
import pytest

import gasabs


def transmittance(file, term):
    g = gasabs.GaseousTransmittance(gasabs.open_gas_lut())
    g.pressure, g.air_mass, g.gas_tc['h2o'] = 1013., 2.8, 25.
    t = g.get_coupled_transmittance(2.8, term, aot550=0.1, coupling=gasabs.GasCoupling(file))
    return g.get_gaseous_transmittance().squeeze(), t.squeeze()


def test_other_windows_unchanged():
    old, new = (pd.read_csv(f, comment='#') for f in (gasabs.GAS_COUPLING_PPLD_FILE, gasabs.GAS_COUPLING_PPLD_H2O700_FILE))
    assert set(new.window) - set(old.window) == {'H2O-700'}
    pd.testing.assert_frame_equal(new[new.window != 'H2O-700'].reset_index(drop=True), old)


@pytest.mark.parametrize('term, sign', [('atm', 1), ('w', -1)])
def test_only_the_gap_changes(term, sign):
    direct, old = transmittance(gasabs.GAS_COUPLING_PPLD_FILE, term)
    _, new = transmittance(gasabs.GAS_COUPLING_PPLD_H2O700_FILE, term)
    wl = old.wl.values
    gap = (wl >= 698) & (wl <= 712)
    np.testing.assert_array_equal(new.values[~gap], old.values[~gap])
    # path reflectance: less absorption than the direct beam; water-leaving term: more
    assert sign * float((new - direct).values[gap].mean()) > 1e-3
