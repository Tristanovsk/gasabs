r'''
Coupling of the tropospheric NO2 absorption with the scattering.

The processors correct the NO2 with the direct-beam transmittance of the total column (CAMS ``tcno2``),
:math:`T = \exp(-m\, k\, C)`, on the whole TOA signal. That is right for the stratospheric NO2, above the
scattering, but not for the NO2 near the surface (pollution, boundary layer): the photons of the path reflectance
are scattered above it and cross only part of the column, those of the water-leaving signal and of the irradiance
cross it along paths longer than the geometric one. With an effective column per term,

.. math::

   C_X = C_{strat} + \eta_X\, C_{trop}, \qquad T_X = \exp(-m\, k\, C_X)

where :math:`C_{strat}` is the stratospheric column (fixed, :py:data:`NO2_STRAT`), :math:`C_{trop} = C - C_{strat}`
the tropospheric excess and :math:`\eta_X` the factor of the term ``X``: ``'atm'`` (path reflectance), ``'w'``
(water-leaving signal, downward and upward transmittance), ``'Ed'`` (irradiance) and ``'dir'`` (direct beam,
:math:`\eta = 1`). For a total column below :math:`C_{strat}`, all the NO2 is stratospheric.

The factors (table ``gas_coupling_no2.csv``) come from SOS-ABS coupled simulations (radcalnet_oc,
scripts/sos_abs_coupling/make_luts_no2.py, commit b1b1307): NO2 alone, US mid-latitude profile, 1e16 molec cm-2
added in 0-1 km (``layer='bl'``, boundary layer) or in 2-5 km (``'ft'``, free troposphere), WMO maritime or urban
aerosols, CKD 5 cm-1, 365-560 nm; :math:`\eta_X = \ln(T_X(strat) / T_X(layer)) / (m\, \tau_{layer})`, per SZA and
AOT(550), at VZA 30 deg (relative azimuth 90 deg). At 412 nm, SZA 40, AOT 0.15: :math:`\eta_{atm}` 0.29 (bl,
maritime), 0.25 (bl, urban), 0.63 (ft); :math:`\eta_w` and :math:`\eta_{Ed}` 1.2. With the direct-beam correction of
the total column, :math:`\rho_w` is too high by 1.8e-3 (maritime) and 2.5e-3 (urban) at 412 nm for 1e16 molec cm-2 in
the boundary layer (SZA 40), up to 1e-2 at SZA 70.

Above 470 nm the absorption is weak (T > 0.999) and the factor of the path reflectance is noisy (+-0.1); its effect is
negligible there. Outside the wavelengths of the table the factors of its edges are used.
'''
import numpy as np
import pandas as pd

from .files import GAS_COUPLING_NO2_FILE

#: molecules per cm2 for a column of 1 kg m-2 of NO2 (N_A / M_NO2, M_NO2 = 46.0055 g mol-1)
NO2_MOLEC_CM2_PER_KG_M2 = 6.02214076e23 / 46.0055e-3 / 1e4
#: stratospheric NO2 column (kg m-2): 3e15 molec cm-2, middle of the climatological 2-4e15
NO2_STRAT = 3.0e15 / NO2_MOLEC_CM2_PER_KG_M2
NO2_TERMS = ('dir', 'atm', 'w', 'Ed')
NO2_LAYERS = ('bl', 'ft')
NO2_AEROSOLS = ('maritime', 'urban')
_COLUMN = {'atm': 'R0', 'w': 'A', 'Ed': 'Ed'}


def split_no2_column(tc, strat=NO2_STRAT):
    '''
    Stratospheric and tropospheric parts of a total NO2 column.

    :param tc: total column (kg m-2, as CAMS ``tcno2``), scalar or array
    :param strat: stratospheric column (kg m-2)
    :return: (stratospheric, tropospheric) columns, ``min(tc, strat)`` and ``max(tc - strat, 0)``
    '''
    return np.minimum(tc, strat), np.maximum(tc - strat, 0.)


class NO2Coupling:
    '''
    Factors :math:`\\eta_X` of the tropospheric NO2 column per term of the TOA signal.

    :param layer: vertical position of the tropospheric NO2, ``'bl'`` (0-1 km, pollution) or ``'ft'`` (2-5 km)
    :param aerosol: aerosol model of the table, ``'maritime'`` or ``'urban'``
    :param strat: stratospheric column (kg m-2)
    :param file: coefficient table; None: :py:data:`gasabs.GAS_COUPLING_NO2_FILE`
    '''

    def __init__(self, layer='bl', aerosol='maritime', strat=NO2_STRAT, file=None):
        if layer not in NO2_LAYERS:
            raise ValueError(f'layer must be one of {NO2_LAYERS}, not {layer!r}')
        if aerosol not in NO2_AEROSOLS:
            raise ValueError(f'aerosol must be one of {NO2_AEROSOLS}, not {aerosol!r}')
        t = pd.read_csv(file or GAS_COUPLING_NO2_FILE, comment='#')
        t = t[(t.layer == layer) & (t.aerosol == aerosol)]
        self.layer, self.aerosol, self.strat = layer, aerosol, strat
        self.wl = np.sort(t.wl.unique()) * 1e3          # nm
        self.sza = np.sort(t.sza.unique())
        self.aot550 = np.sort(t.aot550.unique())
        t = t.set_index(['wl', 'sza', 'aot550']).sort_index()
        shape = (self.wl.size, self.sza.size, self.aot550.size)
        self.table = {k: t[c].values.reshape(shape) for k, c in _COLUMN.items()}

    def eta(self, term, wl, sza=None, aot550=None):
        '''
        Factor of the tropospheric column for a term, linear interpolation in wavelength, SZA and AOT(550)
        (clipped to the table); a SZA or AOT of None averages the table over it.

        :param term: ``'dir'``, ``'atm'``, ``'w'`` or ``'Ed'``
        :param wl: wavelengths (nm), scalar or 1-D array
        :param sza: solar zenith angle (deg)
        :param aot550: aerosol optical thickness at 550 nm
        :return: array of the shape of ``wl``
        '''
        if term not in NO2_TERMS:
            raise ValueError(f'term must be one of {NO2_TERMS}, not {term!r}')
        wl = np.asarray(wl, dtype=float)
        if term == 'dir':
            return np.ones_like(wl)
        x = self.table[term]
        x = x.mean(axis=1) if sza is None else _interp_axis(x, self.sza, sza, axis=1)
        x = x.mean(axis=1) if aot550 is None else _interp_axis(x, self.aot550, aot550, axis=1)
        return np.interp(wl, self.wl, x)

    def column(self, tc, term, wl, sza=None, aot550=None):
        '''
        Effective NO2 column of a term, :math:`C_{strat} + \\eta_X C_{trop}` (kg m-2), for the transmittance
        :math:`\\exp(-m\\, k(\\lambda)\\, C_X)`.

        :param tc: total column (kg m-2), scalar or array (broadcast against ``wl`` on a last axis)
        :param term: see :py:meth:`eta`
        :param wl: wavelengths (nm), 1-D
        :return: array ``tc.shape + wl.shape``
        '''
        s, t = split_no2_column(np.asarray(tc, dtype=float)[..., None], self.strat)
        return s + self.eta(term, wl, sza, aot550) * t


def _interp_axis(x, nodes, value, axis):
    '''Linear interpolation of ``x`` along ``axis`` at the scalar ``value`` (clipped to the nodes); the axis is
    removed.'''
    value = float(np.clip(value, nodes[0], nodes[-1]))
    i = int(np.clip(np.searchsorted(nodes, value) - 1, 0, len(nodes) - 2))
    f = (value - nodes[i]) / (nodes[i + 1] - nodes[i])
    return (1 - f) * np.take(x, i, axis=axis) + f * np.take(x, i + 1, axis=axis)
