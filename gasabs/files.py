'''
Tables of the package and their registry (``data/registry.yml``: checksum and provenance of each table).
'''
from importlib.resources import files

import yaml

DATA = files('gasabs.data')
#: REPTRAN fine absorption optical thickness of the gases, normalized to a unit column (1000 hPa)
GAS_LUT_FILE = DATA / 'lut_abs_opt_thickness_normalized.nc'
#: H2O absorption at the REPTRAN fine representative wavelengths, with their weights (H2OReptran)
H2O_REPTRAN_FILE = DATA / 'h2o_reptran_fine.nc'
#: water-vapour transmittance of the PRISMA bands (air mass, water-vapour column)
WATER_VAPOR_TRANSMITTANCE_FILE = DATA / 'water_vapor_transmittance.nc'
#: line-by-line O2 vertical optical thickness in the O2-B and O2-A bands (HITRAN)
O2_LBL_FILE = DATA / 'o2_lbl_tau.nc'
#: coupling table, effective air masses and blend (GasCoupling forms 'eta', 'blend')
GAS_COUPLING_ETA_FILE = DATA / 'gas_coupling_eta.csv'
#: coupling table, photon path-length model (GasCoupling form 'ppld'), 684-990 nm, default of gasabs up to 0.4: no window
#: at 698-712 nm (direct transmittance there)
GAS_COUPLING_PPLD_V2_FILE = DATA / 'gas_coupling_ppld.csv'
#: the same table with the window H2O-700 (698-712 nm)
GAS_COUPLING_PPLD_H2O700_FILE = DATA / 'gas_coupling_ppld_h2o700.csv'
#: default photon path-length table
GAS_COUPLING_PPLD_FILE = GAS_COUPLING_PPLD_H2O700_FILE
#: photon path-length model over 364-2500 nm (19 windows, fitted for hGRS), without the window 698-712 nm
GAS_COUPLING_PPLD_FULLRANGE_V3_FILE = DATA / 'gas_coupling_ppld_fullrange.csv'
#: the same table with the window H2O-700 (20 windows); option of hGRS
GAS_COUPLING_PPLD_FULLRANGE_FILE = DATA / 'gas_coupling_ppld_fullrange_h2o700.csv'
#: coupling of the tropospheric NO2: factor of the column per term (NO2Coupling)
GAS_COUPLING_NO2_FILE = DATA / 'gas_coupling_no2.csv'
REGISTRY_FILE = DATA / 'registry.yml'


def registry():
    '''Registry of the tables: ``{file name: {sha256, size, description, provenance...}}``.'''
    with REGISTRY_FILE.open() as f:
        return yaml.safe_load(f)['tables']


def verify():
    '''
    Check the tables against the checksums of the registry.

    :return: dict ``{file name: True/False}``
    '''
    import hashlib
    out = {}
    for name, entry in registry().items():
        h = hashlib.sha256((DATA / name).read_bytes()).hexdigest()
        out[name] = h == entry['sha256']
    return out


def table_file(name):
    '''
    Path of a table of the package from its file name (a key of the registry).

    :raises KeyError: name not in the registry
    '''
    if name not in registry():
        raise KeyError(f'{name!r} is not a table of gasabs: {sorted(registry())}')
    return DATA / name


def open_gas_lut(engine=None):
    '''
    Normalized absorption optical thickness of the gases (:py:class:`xarray.Dataset`, variables ``ch4``,
    ``co``, ``co2``, ``h2o``, ``n2o``, ``no2``, ``o2``, ``o3``, ``o4``, dimension ``wl`` in nm), loaded in memory.

    :param engine: xarray engine of the NetCDF file
    '''
    import xarray as xr
    with xr.open_dataset(GAS_LUT_FILE, engine=engine) as ds:
        return ds.load()
