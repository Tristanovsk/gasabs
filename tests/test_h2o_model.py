"""Setting h2o_model of GaseousTransmittance and TermTransmittance: 'mean_tau' (default, gasabs 0.3) and
'representative' (H2OReptran outside the cells of the line-by-line O2)."""

import numpy as np
import pytest
import xarray as xr

import gasabs
from gasabs import GasCoupling, GaseousTransmittance, H2OReptran, TermTransmittance, path_length_transmittance

W, M = 25., 2.5


@pytest.fixture(scope='module')
def lut():
    return gasabs.open_gas_lut()


@pytest.fixture(scope='module')
def wl(lut):
    return lut.wl.values


@pytest.fixture(scope='module')
def h2o(wl):
    return H2OReptran(wl)


@pytest.fixture(scope='module')
def band940(wl):
    return (wl > 930.) & (wl < 960.)


def gas(lut, o2_model='lbl', h2o_model=None, air_mass=M):
    g = GaseousTransmittance(lut, o2_model=o2_model, h2o_model=h2o_model)
    g.pressure = 1013.
    g.gas_tc['h2o'] = W
    g.air_mass = air_mass
    return g


def test_defaults_and_invalid(lut):
    assert gasabs.H2O_MODEL == 'mean_tau' and GaseousTransmittance.DEFAULT_H2O_MODEL == 'mean_tau'
    assert GaseousTransmittance(lut).h2o_model == 'mean_tau'
    with pytest.raises(ValueError):
        GaseousTransmittance(lut, h2o_model='lbl')
    with pytest.raises(ValueError):
        TermTransmittance(lut, 1., h2o_model='lbl')


@pytest.mark.parametrize('o2_model', ['lbl', 'reptran'])
def test_mean_tau_is_the_default(lut, o2_model):
    a, b = gas(lut, o2_model), gas(lut, o2_model, 'mean_tau')
    assert not b.h2o_rep_mask.any()
    np.testing.assert_array_equal(a.get_gaseous_transmittance(), b.get_gaseous_transmittance())
    np.testing.assert_array_equal(a.get_path_length_transmittance(M, 1.2, 0.3), b.get_path_length_transmittance(M, 1.2, 0.3))
    cp = GasCoupling(gasabs.GAS_COUPLING_PPLD_FILE)
    np.testing.assert_array_equal(a.get_coupled_transmittance(M, 'atm', 0.1, cp),
                                  b.get_coupled_transmittance(M, 'atm', 0.1, cp))


@pytest.mark.parametrize('o2_model', ['lbl', 'reptran'])
def test_direct_representative(lut, h2o, o2_model):
    a, b = gas(lut, o2_model), gas(lut, o2_model, 'representative')
    mask = b.h2o_rep_mask
    # the line-by-line O2 cells keep the mean optical thickness of H2O
    if o2_model == 'lbl':
        assert not (mask & b.o2_lbl.mask).any()
        np.testing.assert_array_equal(mask, h2o.mask & ~b.o2_lbl.mask)
    else:
        np.testing.assert_array_equal(mask, h2o.mask)
    t = b.Tgas('h2o').values
    np.testing.assert_array_equal(t[mask], h2o.transmittance(W, M)[mask])
    np.testing.assert_array_equal(t[~mask], a.Tgas('h2o').values[~mask])
    ta, tb = a.get_gaseous_transmittance().values, b.get_gaseous_transmittance().values
    np.testing.assert_array_equal(ta[~mask], tb[~mask])


def test_less_absorption_in_the_saturated_band(lut, band940):
    a, b = gas(lut), gas(lut, h2o_model='representative')
    assert b.get_gaseous_transmittance().values[band940].mean() > a.get_gaseous_transmittance().values[band940].mean() + 0.03


def test_broadcast(lut):
    m = xr.DataArray([2., 2.5, 3.], dims='vza')
    b = gas(lut, h2o_model='representative', air_mass=m)
    t = b.get_gaseous_transmittance()
    assert t.dims == ('vza', 'wl')
    np.testing.assert_array_equal(t.isel(vza=1).values, gas(lut, h2o_model='representative').get_gaseous_transmittance().values)
    b.air_mass = np.array([2., 3.])
    with pytest.raises(ValueError):
        b.Tgas('h2o')


def test_path_length_limit_is_the_direct_beam(lut):
    b = gas(lut, o2_model='reptran', h2o_model='representative')
    tp = b.get_path_length_transmittance(M, 1., 1e-9).values
    b.air_mass = M
    td = b.get_gaseous_transmittance(gases=['h2o']).values
    mask = b.h2o_rep_mask
    np.testing.assert_allclose(tp[mask], td[mask], atol=1e-4)  # s2 clipped to S2_MIN


def test_path_length_and_mixture(lut, h2o):
    b = gas(lut, o2_model='reptran', h2o_model='representative')
    mask = b.h2o_rep_mask
    b.air_mass = M
    tau_other = b.get_optical_path(gases=[]).values[None, :]
    one = b.get_path_length_transmittance(M, 1.2, 0.3).values
    ref = h2o.transmittance_path_length([W], [M], [1.2], [0.3], tau_add=tau_other)[0]
    np.testing.assert_allclose(one[mask], ref[mask], rtol=1e-12)
    mix = b.get_path_length_transmittance(M, 1.2, 0.3, mixture=(0.2, 0.5, 5.)).values
    ref_h = h2o.transmittance_path_length([W], [M], [0.5], [5.], tau_add=tau_other)[0]
    np.testing.assert_allclose(mix[mask], (0.8 * ref + 0.2 * ref_h)[mask], rtol=1e-12)
    # outside the table: the mean optical thickness
    a = gas(lut, o2_model='reptran')
    np.testing.assert_array_equal(mix[~mask], a.get_path_length_transmittance(M, 1.2, 0.3, mixture=(0.2, 0.5, 5.)).values[~mask])


@pytest.mark.parametrize('table', [gasabs.GAS_COUPLING_PPLD_FILE, gasabs.GAS_COUPLING_ETA_FILE], ids=['ppld', 'eta'])
@pytest.mark.parametrize('term', ['atm', 'w', 'Ed'])
def test_coupled(lut, band940, table, term):
    cp = GasCoupling(table)
    m = xr.DataArray([2., 3.], dims='vza')
    ta = gas(lut).get_coupled_transmittance(m, term, 0.1, cp)
    tb = gas(lut, h2o_model='representative').get_coupled_transmittance(m, term, 0.1, cp)
    assert ta.dims == tb.dims and ta.shape == tb.shape
    assert (tb.values[:, band940].mean(axis=1) > ta.values[:, band940].mean(axis=1) + 0.02).all()


# TermTransmittance (interface of hGRS) -----------------------------------------------------------------------
ARGS = dict(air_mass=M, pressure=1013., to3c=6.5e-3, tno2c=3e-6, tch4c=1e-2)


@pytest.mark.parametrize('o2_model', ['lbl_o2b', 'lbl', 'reptran'])
def test_terms(lut, h2o, band940, o2_model):
    a = TermTransmittance(lut, 1., o2_model=o2_model)
    b = TermTransmittance(lut, 1., o2_model=o2_model, h2o_model='representative')
    assert not a.h2o_rep_mask.any()
    mask = b.h2o_rep_mask
    if b.o2_lbl is not None:
        assert not (mask & b.o2_lbl.mask).any()
    for term in ('dir', 'atm', 'w'):
        ta, tb = a.total(term, tcwv=W, **ARGS), b.total(term, tcwv=W, **ARGS)
        wa, wb = a.water_vapor(term, M, W), b.water_vapor(term, M, W)
        np.testing.assert_array_equal(ta[~mask], tb[~mask])
        np.testing.assert_array_equal(wa[~mask], wb[~mask])
        assert tb[band940].mean() > ta[band940].mean() + 0.02
    np.testing.assert_array_equal(b.water_vapor('dir', M, W)[mask], h2o.transmittance(W, M)[mask])
    # direct beam: product of the other gases and of the water vapour
    prod = b.other_gases('dir', **ARGS) * b.water_vapor('dir', M, W)
    np.testing.assert_allclose(b.total('dir', tcwv=W, **ARGS)[mask], prod[mask], rtol=1e-12, atol=1e-300)


def test_terms_window(lut, h2o):
    b = TermTransmittance(lut, 1., h2o_model='representative')
    name, ok, _ = next(w for w in b._windows if w[0] == 'H2O-940')
    eta, s2 = b.eta_s2('atm', name, M, 0.1, W / 10.)
    ref = h2o.transmittance_path_length([W], [M], [eta], [s2])[0]
    cells = ok & b.h2o_rep_mask
    np.testing.assert_allclose(b.water_vapor('atm', M, W)[cells], ref[cells], rtol=1e-12)
