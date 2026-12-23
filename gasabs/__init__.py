'''
gasabs: gaseous absorption of the atmosphere and its coupling with the scattering, for the radiative transfer
of the Earth-observation processors (radcalnet_oc, hGRS, GRS, S3FLEX, invRrs).

* :py:class:`GaseousTransmittance`: direct transmittance (REPTRAN fine table, line-by-line O2 in the O2-B and
  O2-A bands), photon path-length transmittance and coupled transmittance of each term of the signal;
* :py:class:`H2OReptran`: water-vapour transmittance averaged over the REPTRAN representative wavelengths
  (saturated lines of the 720, 820, 940 nm... bands), instead of exp(-m tau) of the mean optical thickness;
  used by :py:class:`GaseousTransmittance` and :py:class:`TermTransmittance` with ``h2o_model='representative'``;
* :py:class:`GasCoupling`: coupling tables fitted on SOS-ABS coupled absorption-scattering simulations;
* :py:class:`TermTransmittance`: the same physics from the vertical optical thicknesses, per term of the TOA
  signal, for the processors (interface of hGRS);
* :py:func:`path_length_transmittance`, :py:func:`path_length_transmittance_mixture`;
* the tables, their checksums and provenance (:py:mod:`gasabs.files`).
'''

__version__ = '0.5.0.dev0+h2o700'

from .files import (GAS_LUT_FILE, H2O_REPTRAN_FILE, WATER_VAPOR_TRANSMITTANCE_FILE, O2_LBL_FILE, GAS_COUPLING_ETA_FILE,
                    GAS_COUPLING_PPLD_FILE, GAS_COUPLING_PPLD_V2_FILE, GAS_COUPLING_PPLD_H2O700_FILE,
                    GAS_COUPLING_PPLD_FULLRANGE_FILE, GAS_COUPLING_PPLD_FULLRANGE_V3_FILE, open_gas_lut, registry,
                    table_file, verify)
from .transmittance import (O2_MODELS, O2_MODEL, H2O_MODELS, H2O_MODEL, S2_MIN, Gases, O2LineByLine,
                            GaseousTransmittance, path_length_transmittance, path_length_transmittance_mixture)
from .h2o import H2OReptran
from .coupling import GasCoupling
from .terms import TermTransmittance

__all__ = ['Gases', 'O2LineByLine', 'H2OReptran', 'H2O_REPTRAN_FILE', 'GaseousTransmittance', 'GasCoupling', 'TermTransmittance', 'path_length_transmittance',
           'path_length_transmittance_mixture', 'open_gas_lut', 'registry', 'verify', 'O2_MODELS', 'O2_MODEL',
           'H2O_MODELS', 'H2O_MODEL',
           'S2_MIN', 'GAS_LUT_FILE', 'WATER_VAPOR_TRANSMITTANCE_FILE', 'O2_LBL_FILE', 'GAS_COUPLING_ETA_FILE',
           'GAS_COUPLING_PPLD_FILE', 'GAS_COUPLING_PPLD_V2_FILE', 'GAS_COUPLING_PPLD_H2O700_FILE',
           'GAS_COUPLING_PPLD_FULLRANGE_FILE', 'GAS_COUPLING_PPLD_FULLRANGE_V3_FILE', 'table_file']
