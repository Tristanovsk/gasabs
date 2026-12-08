'''
gasabs: gaseous absorption of the atmosphere and its coupling with the scattering, for the radiative transfer
of the Earth-observation processors (radcalnet_oc, hGRS, GRS, S3FLEX, invRrs).

* :py:class:`GaseousTransmittance`: direct transmittance (REPTRAN fine table, line-by-line O2 in the O2-B and
  O2-A bands), photon path-length transmittance and coupled transmittance of each term of the signal;
* :py:class:`GasCoupling`: coupling tables fitted on SOS-ABS coupled absorption-scattering simulations;
* :py:func:`path_length_transmittance`, :py:func:`path_length_transmittance_mixture`;
* the tables, their checksums and provenance (:py:mod:`gasabs.files`).
'''

__version__ = '0.1.0'

from .files import (GAS_LUT_FILE, WATER_VAPOR_TRANSMITTANCE_FILE, O2_LBL_FILE, GAS_COUPLING_ETA_FILE,
                    GAS_COUPLING_PPLD_FILE, open_gas_lut, registry, verify)
from .transmittance import (O2_MODELS, O2_MODEL, S2_MIN, Gases, O2LineByLine, GaseousTransmittance,
                            path_length_transmittance, path_length_transmittance_mixture)
from .coupling import GasCoupling

__all__ = ['Gases', 'O2LineByLine', 'GaseousTransmittance', 'GasCoupling', 'path_length_transmittance',
           'path_length_transmittance_mixture', 'open_gas_lut', 'registry', 'verify', 'O2_MODELS', 'O2_MODEL',
           'S2_MIN', 'GAS_LUT_FILE', 'WATER_VAPOR_TRANSMITTANCE_FILE', 'O2_LBL_FILE', 'GAS_COUPLING_ETA_FILE',
           'GAS_COUPLING_PPLD_FILE']
