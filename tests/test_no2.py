import numpy as np
import pandas as pd
import pytest

import gasabs
from gasabs import NO2Coupling, split_no2_column, NO2_STRAT, NO2_MOLEC_CM2_PER_KG_M2


def test_registry():
    assert gasabs.verify()['gas_coupling_no2.csv']


def test_units():
    # 5.1e15 molec cm-2 (background profile of SOS-ABS) = 3.896e-6 kg m-2
    assert 5.1e15 / NO2_MOLEC_CM2_PER_KG_M2 == pytest.approx(3.896e-6, rel=1e-3)
    assert NO2_STRAT * NO2_MOLEC_CM2_PER_KG_M2 == pytest.approx(3e15)


def test_split():
    s, t = split_no2_column(np.array([1e-6, NO2_STRAT, 2e-5]))
    np.testing.assert_allclose(s, [1e-6, NO2_STRAT, NO2_STRAT])
    np.testing.assert_allclose(t, [0., 0., 2e-5 - NO2_STRAT])


def test_eta_nodes():
    """At a node of the table, eta is the table value."""
    t = pd.read_csv(gasabs.GAS_COUPLING_NO2_FILE, comment='#')
    r = t[(t.layer == 'bl') & (t.aerosol == 'urban') & (t.sza == 40.) & (t.aot550 == 0.15)
          & np.isclose(t.wl, 0.411989)].iloc[0]
    c = NO2Coupling('bl', 'urban')
    assert c.eta('atm', 411.989, 40., 0.15) == pytest.approx(r.R0)
    assert c.eta('w', 411.989, 40., 0.15) == pytest.approx(r.A)
    assert c.eta('Ed', 411.989, 40., 0.15) == pytest.approx(r.Ed)
    assert c.eta('dir', 411.989) == 1.


def test_eta_values():
    """Boundary-layer NO2: the path reflectance sees about 0.3 of the column, the transmitted terms 1.2."""
    wl = np.array([350., 412., 443., 600.])
    for aerosol, lo, hi in (('maritime', 0.25, 0.40), ('urban', 0.18, 0.32)):
        e = NO2Coupling('bl', aerosol).eta('atm', wl[1:3], 40., 0.15)
        assert np.all((e > lo) & (e < hi))
    e = NO2Coupling('bl').eta('w', wl)
    assert np.all((e > 1.05) & (e < 1.4))
    # outside the table: the edges
    c = NO2Coupling('ft')
    assert c.eta('atm', 350.) == c.eta('atm', c.wl[0]) and c.eta('atm', 600.) == c.eta('atm', c.wl[-1])
    assert np.all(c.eta('atm', wl[1:3]) > NO2Coupling('bl').eta('atm', wl[1:3]))


def test_column():
    c = NO2Coupling('bl')
    wl = np.array([412., 443.])
    tc = np.array([[1e-6, 2e-5]])
    col = c.column(tc, 'atm', wl, 40., 0.15)
    assert col.shape == (1, 2, 2)
    np.testing.assert_allclose(col[0, 0], 1e-6)                   # all stratospheric
    np.testing.assert_allclose(col[0, 1], NO2_STRAT + c.eta('atm', wl, 40., 0.15) * (2e-5 - NO2_STRAT))
    np.testing.assert_allclose(c.column(tc, 'dir', wl)[0, 1], 2e-5)


def test_invalid():
    with pytest.raises(ValueError):
        NO2Coupling('pbl')
    with pytest.raises(ValueError):
        NO2Coupling().eta('R0', 412.)
