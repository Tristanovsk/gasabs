"""
Reference transmittances of the gas code, computed with radcalnet_oc (or with gasabs, for a check).

The cases cover the public functions: direct transmittance (REPTRAN and line-by-line O2), optical path, coupled
transmittance of the three terms with the two coupling tables of the package (eta / blend, ppld), the form ppld2
(synthetic table of the tests), the path-length functions and the line-by-line O2 cells. The values are kept
on a subset of the wavelengths: every channel of 680-1000 nm and 1280-1450 nm (coupling windows, O2 bands,
saturated H2O) and one channel in 25 elsewhere.

Usage::

    # reference: radcalnet_oc at a given commit first on PYTHONPATH
    PYTHONPATH=/path/to/radcalnet_oc_worktree python scripts/make_reference.py --impl radcalnet_oc \
        --out tests/reference/reference_radcalnet_oc_5e5d1da.nc
    python scripts/make_reference.py --impl gasabs --out /tmp/check.nc
"""
import argparse
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

AIR_MASS = xr.DataArray([1.2, 2.5, 4.0], dims='m', coords={'m': [1.2, 2.5, 4.0]})
AOT = xr.DataArray([0.05, 0.3], dims='aot', coords={'aot': [0.05, 0.3]})
H2O = 25.          # kg m-2
PRESSURE = 1013.
TERMS = ('atm', 'w', 'Ed')
O2_MODELS = ('reptran', 'lbl')


def implementation(name):
    '''Classes, functions and table paths of an implementation, dict.'''
    if name == 'gasabs':
        import gasabs as g
        return dict(version=g.__version__, file=g.__file__, GT=g.GaseousTransmittance, GC=g.GasCoupling,
                    O2=g.O2LineByLine, pl=g.path_length_transmittance, plm=g.path_length_transmittance_mixture,
                    gas_lut=g.GAS_LUT_FILE, eta=g.GAS_COUPLING_ETA_FILE, ppld=g.GAS_COUPLING_PPLD_V2_FILE)
    import radcalnet_oc as r
    from radcalnet_oc import kernel as k
    from importlib.resources import files
    return dict(version=r.__version__, file=r.__file__, GT=k.GaseousTransmittance, GC=k.GasCoupling,
                O2=k.O2LineByLine, pl=k.path_length_transmittance,
                plm=getattr(k, 'path_length_transmittance_mixture', None),
                gas_lut=files('radcalnet_oc.data.lut.gases') / 'lut_abs_opt_thickness_normalized.nc',
                eta=k.GAS_COUPLING_FILE, ppld=k.GAS_COUPLING_PPLD_FILE)


def wl_subset(wl):
    '''Indices of the stored wavelengths.'''
    dense = ((wl >= 680) & (wl <= 1000)) | ((wl >= 1280) & (wl <= 1450))
    sparse = np.zeros(wl.size, dtype=bool)
    sparse[::25] = True
    return np.flatnonzero(dense | sparse)


def ppld2_table(ppld_file):
    '''Synthetic ppld / ppld2 tables of the tests (window H2O-1380, term atm).'''
    base = pd.read_csv(ppld_file, comment='#')
    base = base[base.window == base.window.iloc[0]]
    row = base[base.term == 'atm'].iloc[0].copy()
    row['window'], row['wl_min'], row['wl_max'] = 'H2O-1380', 1280., 1568.
    row['form'] = 'ppld2'
    for k, v in dict(f0=-1.3, f1=-0.1, f2=-7., f3=0., eh0=0.02, eh1=0.01, sh0=4., sh1=0.).items():
        row[k] = v
    return pd.DataFrame([row])


def compute(impl):
    '''Reference dataset of an implementation.'''
    I = implementation(impl)
    with xr.open_dataset(I['gas_lut']) as ds:
        gas_lut = ds.load()
    idx = wl_subset(gas_lut.wl.values)
    keep = lambda da: da.isel(wl=idx).transpose(..., 'wl').astype(float)
    out = {}
    for o2 in O2_MODELS:
        gt = I['GT'](gas_lut, o2_model=o2)
        gt.pressure = PRESSURE
        gt.gas_tc['h2o'] = H2O
        gt.air_mass = AIR_MASS
        out[f'Tg_direct_{o2}'] = keep(gt.get_gaseous_transmittance())
        if hasattr(gt, 'get_optical_path'):
            out[f'optical_path_{o2}'] = keep(gt.get_optical_path(gases=('h2o',)))
        for table in ('eta', 'ppld'):
            cp = I['GC'](I[table])
            for term in TERMS:
                m = AIR_MASS / 2 if term == 'Ed' else AIR_MASS
                t = gt.get_coupled_transmittance(m, term, AOT, cp)
                out[f'T_{table}_{term}_{o2}'] = keep(t.assign_coords(m=AIR_MASS.m))
    if I['plm'] is not None:
        gt = I['GT'](gas_lut, o2_model='reptran')
        gt.pressure = PRESSURE
        gt.gas_tc['h2o'] = H2O
        gt.air_mass = AIR_MASS
        out['T_ppld2_atm_reptran'] = keep(gt.get_coupled_transmittance(AIR_MASS, 'atm', AOT,
                                                                         I['GC'](ppld2_table(I['ppld']))))
    x = xr.DataArray(np.r_[0., np.logspace(-4, 5, 46)], dims='x')
    s2 = xr.DataArray([1e-6, 0.05, 0.5, 2.], dims='s2')
    out['path_length'] = xr.DataArray(I['pl'](x.values[None, :], s2.values[:, None]), dims=('s2', 'x'))
    if I['plm'] is not None:
        out['path_length_mixture'] = xr.DataArray(
            I['plm'](x.values[None, :], 0.7, s2.values[:, None], 0.2, 0.03, 4.), dims=('s2', 'x'))
    lbl = I['O2'](gas_lut.wl.values)
    f = np.array([0., 0.5, 1., 2.5, 6.])
    out['o2_lbl_cells'] = xr.DataArray(lbl.transmittance(f)[:, lbl.mask], dims=('factor', 'cell'))
    out['o2_lbl_cell_wl'] = xr.DataArray(gas_lut.wl.values[lbl.mask], dims='cell')
    ds = xr.Dataset(out).assign_coords(x=x.values, s2=s2.values, factor=f)
    ds.attrs.update(implementation=impl, version=I['version'], module=str(I['file']), pressure=PRESSURE,
                    h2o_kg_m2=H2O)
    try:
        root = Path(I['file']).resolve().parents[1]
        ds.attrs['commit'] = subprocess.run(['git', '-C', str(root), 'rev-parse', '--short', 'HEAD'],
                                            capture_output=True, text=True).stdout.strip()
        ds.attrs['dirty'] = int(bool(subprocess.run(['git', '-C', str(root), 'status', '--porcelain', '--',
                                                     str(Path(I['file']).parent)],
                                                    capture_output=True, text=True).stdout.strip()))
    except Exception:
        pass
    return ds


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--impl', choices=('radcalnet_oc', 'gasabs'), default='radcalnet_oc')
    p.add_argument('--out', required=True)
    a = p.parse_args()
    ds = compute(a.impl)
    enc = {v: {'zlib': True, 'complevel': 4} for v in ds.data_vars}
    ds.to_netcdf(a.out, encoding=enc)
    print(a.out, ds.attrs, f'{Path(a.out).stat().st_size / 1e6:.1f} MB')


if __name__ == '__main__':
    main()
