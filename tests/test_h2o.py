"""Water-vapour transmittance at the REPTRAN representative wavelengths (H2OReptran)."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from gasabs import H2O_REPTRAN_FILE, H2OReptran, open_gas_lut, path_length_transmittance

REFERENCE = Path(__file__).parent / 'reference' / 'h2o_reptran_uvspec.csv'


@pytest.fixture(scope='module')
def wl():
    return open_gas_lut().wl.values


@pytest.fixture(scope='module')
def h2o(wl):
    return H2OReptran(wl)


def band_mean(wl, t, centre, fwhm):
    g = np.exp(-4 * np.log(2) * ((wl - centre) / fwhm) ** 2)
    return np.trapezoid(g * t, wl, axis=-1) / np.trapezoid(g, wl)


def test_table():
    with xr.open_dataset(H2O_REPTRAN_FILE) as ds:
        # weights of each band sum to 1, absorption >= 0, increasing columns
        sums = pd.Series(ds.weight.values).groupby(ds.band_wl.values).sum()
        np.testing.assert_allclose(sums, 1., atol=1e-6)
        assert (ds.k >= 0).all()
        assert (np.diff(ds.tcwv) > 0).all()


def test_grid_of_the_gaseous_lut(h2o, wl):
    # one REPTRAN band per cell of the gaseous LUT; the two end cells are outside the REPTRAN bands
    assert h2o.mask.sum() == len(wl) - 2
    t = h2o.transmittance(20., 2.)
    assert ((t >= 0) & (t <= 1)).all()
    assert (t[~h2o.mask] == 1).all()


@pytest.mark.parametrize('row', pd.read_csv(REFERENCE).to_dict('records'), ids=lambda r: f"{r['band']}-{r['tcwv']:g}")
def test_uvspec_reference(h2o, wl, row):
    t = band_mean(wl, h2o.transmittance(row['tcwv'], row['air_mass']), row['centre'], row['fwhm'])
    # absorbed fraction within 1 % of libRadtran (saturated 1375 nm band: 3e-4 in transmittance)
    assert abs(t - row['transmittance']) <= max(0.01 * (1 - row['transmittance']), 3e-4)


def test_less_absorption_than_the_mean_optical_thickness(h2o, wl):
    # exp(-m W <k>) <= <exp(-m W k)> (Jensen): the former table absorbs more in the saturated bands
    k_mean = open_gas_lut().h2o.values
    old = band_mean(wl, np.exp(-2.3 * 20. * k_mean), 945., 20.)
    new = band_mean(wl, h2o.transmittance(20., 2.3), 945., 20.)
    assert new > old + 0.03


def test_monotonic_and_broadcast(h2o):
    t = h2o.transmittance(np.array([5., 20., 50.])[:, None], np.array([1., 2., 3.])[None, :])
    assert t.shape == (3, 3, h2o.nwl)
    band = h2o.mask
    assert (np.diff(t[..., band], axis=0) <= 1e-12).all()
    assert (np.diff(t[..., band], axis=1) <= 1e-12).all()
    np.testing.assert_allclose(h2o.transmittance(0., 2.), 1.)


def test_column_out_of_the_table_is_clipped(h2o):
    np.testing.assert_allclose(h2o.k_of(np.array([0.1, 200.])), h2o.k_of(np.array([0.5, 80.])))


def test_path_length(h2o, wl):
    w, m = np.array([20., 20.]), np.array([2., 2.])
    # vanishing variance: direct transmittance at the air mass eta m
    t = h2o.transmittance_path_length(w, m, eta=np.array([1., 1.5]), s2=np.array([1e-9, 1e-9]))
    np.testing.assert_allclose(t[0], h2o.transmittance(20., 2.), atol=1e-4)  # s2 clipped to S2_MIN
    np.testing.assert_allclose(t[1], h2o.transmittance(20., 3.), atol=1e-4)  # s2 clipped to S2_MIN
    # other absorbers, constant in a cell: a factor outside the cells of the table
    tau_add = np.full((2, len(wl)), 0.05)
    t2 = h2o.transmittance_path_length(w, m, eta=np.ones(2), s2=np.full(2, 0.3), tau_add=tau_add)
    out = ~h2o.mask
    np.testing.assert_allclose(t2[:, out], path_length_transmittance(0.05, 0.3))
    assert (t2[:, h2o.mask] <= h2o.transmittance_path_length(w, m, np.ones(2), np.full(2, 0.3))[:, h2o.mask]).all()


def test_coarse_grid_averages_the_bands(h2o):
    # a cell holding several REPTRAN bands is their mean; a grid finer than the bands takes the nearest band
    lut = h2o.transmittance(20., 2.)
    h2o_wl = open_gas_lut().wl.values
    coarse_wl = np.arange(930., 960.01, 10.)
    coarse = H2OReptran(coarse_wl).transmittance(20., 2.)
    inside = (h2o_wl >= 935.) & (h2o_wl < 945.)
    np.testing.assert_allclose(coarse[1], lut[inside].mean(), rtol=1e-3)
    fine_wl = np.arange(935., 945., 0.01)
    fine = H2OReptran(fine_wl).transmittance(20., 2.)
    assert H2OReptran(fine_wl).mask.all()
    np.testing.assert_allclose(fine.mean(), lut[inside].mean(), atol=0.01)
