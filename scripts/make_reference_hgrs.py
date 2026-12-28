"""
Reference transmittances of the per-term interface (hGRS), computed with hGRS (``hgrs.gas_coupling.GasTransmittance``)
or with gasabs (``gasabs.TermTransmittance``, for a check).

Cases: the three O2 models, the two couplings, the two coefficient tables (7 windows 684-990 nm, full range
364-2500 nm), the methods ``total``, ``other_gases``, ``water_vapor`` and ``water_vapor_table`` for the terms
``dir``, ``atm`` and ``w``, two geometries. The values are kept on one channel in 4 of 680-1000 nm and 1280-1450 nm and
on one channel in 60 elsewhere.

Usage::

    PYTHONPATH=/path/to/hgrs_worktree python scripts/make_reference_hgrs.py --impl hgrs \
        --out tests/reference/reference_hgrs_<commit>.nc
"""
import argparse
import subprocess
from pathlib import Path

import numpy as np
import xarray as xr

O2_MODELS = ('lbl_o2b', 'lbl', 'reptran')
COUPLINGS = ('path_length', 'decoupled')
TABLES = ('ppld', 'fullrange')
CASES = [dict(air_mass=2.3, pressure=1013., aot550=0.08), dict(air_mass=3.6, pressure=990., aot550=0.3)]
COLUMNS = dict(to3c=6.5e-3, tno2c=3e-6, tch4c=1e-2)
TCWV = 25.            # kg m-2
TCWV_VALUES = [5., 25., 45.]
KAPPA = 1.2           # coef_abs_scat (outside the windows)


def implementation(name):
    '''class, table files, gas LUT file and module of an implementation'''
    if name == 'gasabs':
        import gasabs as g
        return dict(cls=g.TermTransmittance, version=g.__version__, file=g.__file__, gas_lut=g.GAS_LUT_FILE,
                    ppld=g.GAS_COUPLING_PPLD_V2_FILE, fullrange=g.GAS_COUPLING_PPLD_FULLRANGE_V3_FILE)
    import hgrs
    from hgrs import gas_coupling as gc
    from importlib.resources import files
    return dict(cls=gc.GasTransmittance, version=hgrs.__version__, file=hgrs.__file__,
                gas_lut=files('hgrs') / 'data' / 'lut' / 'lut_abs_opt_thickness_normalized.nc',
                ppld=gc.PPLD_FILE, fullrange=files('hgrs') / 'data' / 'aux' / 'gas_coupling_ppld_full.csv')


def wl_subset(wl):
    '''one channel in 4 in 680-1000 nm and 1280-1450 nm, one in 60 elsewhere'''
    i = np.arange(wl.size)
    dense = (((wl >= 680) & (wl <= 1000)) | ((wl >= 1280) & (wl <= 1450))) & (i % 4 == 0)
    return np.flatnonzero(dense | (i % 60 == 0))


def compute(impl):
    I = implementation(impl)
    with xr.open_dataset(I['gas_lut']) as ds:
        gas_lut = ds.load()
    idx = wl_subset(gas_lut.wl.values)
    out = {}
    for o2 in O2_MODELS:
        for coupling in COUPLINGS:
            for table in TABLES:
                if coupling == 'decoupled' and table != 'ppld':
                    continue
                gt = I['cls'](gas_lut, KAPPA, coupling=coupling, o2_model=o2, ppld_file=str(I[table]))
                key = f'{o2}_{coupling}_{table}'
                rows = {}
                for term in ('dir', 'atm', 'w'):
                    for i, c in enumerate(CASES):
                        rows[f'total_{term}_{i}'] = gt.total(term, c['air_mass'], c['pressure'], **COLUMNS,
                                                             tcwv=TCWV, aot550=c['aot550'])
                        rows[f'other_{term}_{i}'] = gt.other_gases(term, c['air_mass'], c['pressure'], **COLUMNS,
                                                                   aot550=c['aot550'], h2o=TCWV / 10.)
                        rows[f'wv_{term}_{i}'] = gt.water_vapor(term, c['air_mass'], TCWV, aot550=c['aot550'])
                    rows[f'wvtable_{term}'] = gt.water_vapor_table(term, CASES[0]['air_mass'], TCWV_VALUES,
                                                                   aot550=0.1).values
                    rows[f'totaltable_{term}'] = gt.total_table(term, CASES[0]['air_mass'], 1013., **COLUMNS,
                                                                tcwv_values=TCWV_VALUES, aot550=0.1).values
                for k, v in rows.items():
                    v = np.asarray(v)
                    dims = ('wl',) if v.ndim == 1 else ('tcwv', 'wl')
                    out[f'{key}__{k}'] = xr.DataArray(v[..., idx], dims=dims)
    ds = xr.Dataset(out).assign_coords(wl=gas_lut.wl.values[idx], tcwv=TCWV_VALUES)
    ds.attrs.update(implementation=impl, version=I['version'], module=str(I['file']))
    root = Path(I['file']).resolve().parents[1]
    run = lambda *a: subprocess.run(['git', '-C', str(root), *a], capture_output=True, text=True).stdout.strip()
    ds.attrs['commit'] = run('rev-parse', '--short', 'HEAD')
    ds.attrs['dirty'] = int(bool(run('status', '--porcelain', '--', str(Path(I['file']).parent))))
    return ds


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--impl', choices=('hgrs', 'gasabs'), default='hgrs')
    p.add_argument('--out', required=True)
    a = p.parse_args()
    ds = compute(a.impl)
    ds.to_netcdf(a.out, encoding={v: {'zlib': True, 'complevel': 4} for v in ds.data_vars})
    print(a.out, ds.attrs, len(ds.data_vars), f'{Path(a.out).stat().st_size / 1e6:.1f} MB')


if __name__ == '__main__':
    main()
