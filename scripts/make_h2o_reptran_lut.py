"""
Build the water-vapour table of gasabs at the REPTRAN representative wavelengths (gasabs/data/h2o_reptran_fine.nc).

The table ``lut_abs_opt_thickness_normalized.nc`` keeps one H2O optical thickness per REPTRAN fine band (about
1 cm-1), so ``exp(-m tau)`` of that mean thickness absorbs too much where the lines saturate (940 nm band: absorbed
fraction of Sentinel-2 B9 +5 %, B8 +17 %, i.e. the column that gives the transmittance is 0.7-0.9 times the true
one; check of 2026-12-12). REPTRAN represents each band by 1 to 18 wavelengths with weights; this table keeps them:

- cross sections of the REPTRAN fine lookup of H2O (``reptran_solar_fine.lookup.H2O.cdf``: temperature
  perturbation, H2O volume mixing ratio (self broadening), pressure), interpolated linearly in log pressure,
  temperature perturbation and mixing ratio, in units of 1e-16 cm2 (bands with a single wavelength reproduce
  uvspec to 0.05 %);
- integrated over the layers of an AFGL profile (libRadtran ``afgl*.dat``, US standard by default, the atmosphere
  of the SOS-ABS coupling tables), with the H2O profile scaled to each column of ``TCWV`` (the absorption per unit
  column grows with the column through the self broadening: B9 transmittance -3 to -8 % between 5 and 50 kg m-2);
- representative wavelengths of the bands 349.9-2600 nm, with the weights of ``reptran_solar_fine.cdf``.

Variables: ``k`` (tcwv, point): vertical optical thickness per unit column (m2 kg-1) at each point, ``weight``
(point), ``band_wl`` (point): centre of the REPTRAN band of the point (nm), ``wl`` (point): representative
wavelength. The transmittance of a band for the column W and the air mass m is
``sum(weight * exp(-m * W * k(W)))`` over its points (gasabs.H2OReptran).

Check against uvspec (libRadtran 2.0, reptran fine, afglms scaled to 20 kg m-2, m = 2.3, S2A responses):
absorbed fraction B4 0.01338 (uvspec 0.01341), B5 0.06428 (0.06386), B7 0.01533 (0.01530), B8 0.07804 (0.07797),
B9 0.76585 (0.76537).

Usage::

    python scripts/make_h2o_reptran_lut.py [--data /usr/local/share/libRadtran/data] [--profile afglus]
"""
import argparse
import datetime
from pathlib import Path

import netCDF4
import numpy as np
import xarray as xr

OUT = Path(__file__).resolve().parents[1] / 'gasabs' / 'data' / 'h2o_reptran_fine.nc'
TCWV = np.array([0.5, 1., 2.5, 5., 10., 15., 20., 25., 30., 40., 50., 60., 80.])   # kg m-2
WL_RANGE = (349.85, 2600.)                                                       # nm, as the REPTRAN table
NA, M_H2O = 6.02214076e23, 18.01528e-3                                           # mol-1, kg mol-1
XSEC_UNIT = 1e-16                                                                # cm2


def layers(afgl):
    '''Layers of an AFGL profile: pressure (Pa, geometric mean), temperature, air and H2O densities (cm-3,
    arithmetic means) and thickness (cm); H2O column (kg m-2).'''
    z, p, t, air, h2o = np.loadtxt(afgl, comments='#', usecols=(0, 1, 2, 3, 6)).T
    lay = {'p': np.sqrt(p[:-1] * p[1:]) * 100., 't': 0.5 * (t[:-1] + t[1:]), 'air': 0.5 * (air[:-1] + air[1:]),
           'h2o': 0.5 * (h2o[:-1] + h2o[1:]), 'dz': np.abs(z[:-1] - z[1:]) * 1e5}
    column = np.sum(lay['h2o'] * lay['dz']) * 1e4 * M_H2O / NA
    return lay, column


def _bracket(grid, x):
    '''Index i and fraction f of x in an increasing grid, clipped to the grid.'''
    i = int(np.clip(np.searchsorted(grid, x) - 1, 0, len(grid) - 2))
    return i, float(np.clip((x - grid[i]) / (grid[i + 1] - grid[i]), 0., 1.))


def optical_thickness(lookup, lay, scale):
    '''Vertical optical thickness at the wavelengths of the lookup for the H2O profile multiplied by `scale`.'''
    xsec = lookup['xsec']                                     # (t_pert, vmr, wvl, pressure), in memory
    p_grid = lookup['pressure']                               # Pa, decreasing
    lp = np.log(p_grid[::-1])
    t_ref, t_pert, vmrs = lookup['t_ref'], lookup['t_pert'], lookup['vmrs']
    tau = np.zeros(xsec.shape[2])
    for i in range(len(lay['dz'])):
        if lay['p'][i] < p_grid.min():
            continue
        j, f = _bracket(lp, np.log(lay['p'][i]))
        hi, lo = len(p_grid) - 1 - j, len(p_grid) - 2 - j     # pressure indices (lower, upper pressure)
        dt = lay['t'][i] - ((1 - f) * t_ref[hi] + f * t_ref[lo])
        k, g = _bracket(t_pert, dt)
        n_h2o = lay['h2o'][i] * scale
        l, h = _bracket(vmrs, n_h2o / lay['air'][i])
        s = 0.
        for pi, wp in ((hi, 1 - f), (lo, f)):
            for ti, wt in ((k, 1 - g), (k + 1, g)):
                for vi, wv in ((l, 1 - h), (l + 1, h)):
                    if wp * wt * wv:
                        s = s + wp * wt * wv * np.asarray(xsec[ti, vi, :, pi], dtype=float)
        tau += s * XSEC_UNIT * n_h2o * lay['dz'][i]
    return tau


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    parser.add_argument('--data', default='/usr/local/share/libRadtran/data', help='libRadtran data folder')
    parser.add_argument('--profile', default='afglus', help='AFGL profile (atmmod/<profile>.dat)')
    parser.add_argument('--output', default=str(OUT))
    args = parser.parse_args()
    data = Path(args.data)

    bands = netCDF4.Dataset(data / 'correlated_k/reptran/reptran_solar_fine.cdf')
    with netCDF4.Dataset(data / 'correlated_k/reptran/reptran_solar_fine.lookup.H2O.cdf') as f:
        f.set_auto_mask(False)
        lookup = {name: f[name][:] for name in ('xsec', 'pressure', 't_ref', 't_pert', 'vmrs', 'wvl_index')}
    lay, column = layers(data / 'atmmod' / f'{args.profile}.dat')

    # points of the bands of the range: representative wavelengths and weights
    wmin, wmax = bands['wvlmin'][:].data, bands['wvlmax'][:].data
    nwvl = bands['nwvl_in_band'][:].data
    iwvl, weight = bands['iwvl'][:].data, bands['iwvl_weight'][:].data       # (max_nwvl_in_band, nbands)
    sel = np.flatnonzero((wmin >= WL_RANGE[0]) & (wmax <= WL_RANGE[1]))
    pt_band = np.concatenate([np.full(nwvl[b], b) for b in sel])
    pt_iwvl = np.concatenate([iwvl[:nwvl[b], b] for b in sel]) - 1          # 0-based in the wvl of the band file
    pt_weight = np.concatenate([weight[:nwvl[b], b] for b in sel])
    wvl_all = bands['wvl'][:].data

    # lookup wavelengths -> points (H2O absent from the lookup: no absorption)
    where = np.full(len(wvl_all), -1)
    where[lookup['wvl_index'][:] - 1] = np.arange(len(lookup['wvl_index'][:]))
    pt_lookup = where[pt_iwvl]

    k = np.zeros((len(TCWV), len(pt_band)), dtype=np.float32)
    for n, w in enumerate(TCWV):
        tau = optical_thickness(lookup, lay, w / column)
        k[n] = np.where(pt_lookup >= 0, tau[np.maximum(pt_lookup, 0)], 0.) / w
        print(f'tcwv {w:5.1f} kg m-2: max k {k[n].max():.4g} m2 kg-1', flush=True)

    ds = xr.Dataset(
        {'k': (('tcwv', 'point'), k,
               {'long_name': 'vertical H2O absorption optical thickness per unit column', 'units': 'm2 kg-1'}),
         'weight': ('point', pt_weight, {'long_name': 'REPTRAN weight of the point in its band'}),
         'band_wl': ('point', 0.5 * (wmin + wmax)[pt_band], {'long_name': 'centre of the REPTRAN band', 'units': 'nm'}),
         'wl': ('point', wvl_all[pt_iwvl], {'long_name': 'representative wavelength', 'units': 'nm'})},
        coords={'tcwv': ('tcwv', TCWV, {'long_name': 'total column water vapour', 'units': 'kg m-2'})},
        attrs={'description': 'H2O absorption at the REPTRAN fine representative wavelengths, per unit column, '
                              'with the REPTRAN weights (transmittance of a band = sum(weight exp(-m W k(W))))',
               'source': 'libRadtran REPTRAN fine (reptran_solar_fine.cdf, reptran_solar_fine.lookup.H2O.cdf)',
               'profile': f'{args.profile}.dat, H2O scaled to each tcwv (natural column {column:.2f} kg m-2), '
                          f'surface pressure {lay["p"][0] / 100:.1f} hPa (layer mean)',
               'generator': 'scripts/make_h2o_reptran_lut.py',
               'date': datetime.date.today().isoformat()})
    enc = {'k': {'zlib': True, 'complevel': 4}, 'weight': {'zlib': True}, 'band_wl': {'zlib': True},
           'wl': {'zlib': True}}
    ds.to_netcdf(args.output, encoding=enc)
    print(f'written {args.output}: {len(pt_band)} points, {len(sel)} bands')


if __name__ == '__main__':
    main()
