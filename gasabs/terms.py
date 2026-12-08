r'''
Gaseous transmittance of the terms of the TOA signal from the vertical optical thicknesses, for the processors
(numpy arrays on the fine grid of the gaseous LUT, one geometry at a time): the interface of hGRS.

The direct-beam transmittance :math:`T_g(\bar M) = \exp(-\bar M \tau_g)` is exact for the light crossing the
atmosphere along straight lines (sun glint, nearly the water-leaving signal). The photons of the **path
reflectance**, scattered by the molecules and aerosols above the absorbers, shortcut part of the absorbing
column and their paths are spread. The transmittance of a term of geometric air mass :math:`m` is computed
channel by channel with a Gamma distribution of the absorber paths (:py:func:`~gasabs.path_length_transmittance`,
form ``'ppld'`` of :py:class:`~gasabs.GasCoupling`):

.. math::

   T = \left(1 + s^2\, \eta\, m\, \tau\right)^{-1/s^2}

where :math:`\tau` is the vertical absorption optical thickness of the channel, :math:`\eta` and :math:`s^2`
given per absorption window and term (``'atm'`` path reflectance, ``'w'`` water-leaving signal). Outside the
windows the direct-beam air mass is used.

Differences with :py:meth:`gasabs.GaseousTransmittance.get_coupled_transmittance` (the interface of
radcalnet_oc), kept so that hGRS 2.1.0 is reproduced:

* in a window, the path-length model is applied to the total optical thickness of the channel (all the gases,
  O3, NO2 and CH4 included, as in the fit on the SOS-ABS simulations), not to H2O and the background gases only;
* the windows are half-open, :math:`[\lambda_{min}, \lambda_{max})`;
* the factor :math:`\kappa` (``coef_abs_scat``) of O2, O4 and CO2 applies outside the windows only;
* ``o2_model='lbl_o2b'``: line-by-line O2 in the O2-B band only (REPTRAN in the O2-A band).

Ported back from hGRS 2.1.0 (``hgrs.gas_coupling.GasTransmittance``, itself ported from radcalnet_oc d4f6c6f).
'''

import numpy as np
import xarray as xr

from .coupling import GasCoupling
from .files import GAS_COUPLING_PPLD_FILE
from .transmittance import O2LineByLine, path_length_transmittance

GAS_COUPLINGS = ('path_length', 'decoupled')
O2_MODELS = ('lbl_o2b', 'lbl', 'reptran')
#: upper limit (nm) of the line-by-line O2 of ``o2_model='lbl_o2b'`` (O2-B band only)
O2B_MAX = 730.
TERMS = ('dir', 'atm', 'w')


class TermTransmittance:
    r'''
    Gaseous transmittance of the terms of the TOA signal on the fine grid of the gaseous LUT, before the
    convolution with the band responses.

    * ``'dir'``: direct beam along the air mass :math:`\bar M` (sun glint);
    * ``'atm'``: path reflectance; ``'w'``: water-leaving signal (path-length model in the windows).

    :param gas_lut: gaseous LUT (normalized optical thicknesses, ``wl`` in nm), e.g. :py:func:`gasabs.open_gas_lut`
    :param coef_abs_scat: factor :math:`\kappa` of the O2, O4 and CO2 optical thickness, used where the
        coupling is not modelled
    :param coupling: ``'path_length'`` or ``'decoupled'`` (direct beam for all the terms)
    :param o2_model: ``'lbl_o2b'`` (line by line in the O2-B band, REPTRAN in the O2-A band), ``'lbl'`` (line by
        line in both bands) or ``'reptran'``. Against the SOS-ABS CKD, the band-mean O2 absorption of REPTRAN is
        42-72 % too strong in the O2-B band and that of the line-by-line table 15-18 % too weak in the O2-A
        band (air masses 1-3.5).
    :param ppld_file: coefficient table of the photon path-length model (form ``'ppld'``), file or
        :py:class:`~gasabs.GasCoupling`; None: :py:data:`gasabs.GAS_COUPLING_PPLD_FILE`
    '''

    def __init__(self, gas_lut, coef_abs_scat, coupling='path_length', o2_model='lbl_o2b', ppld_file=None):
        if coupling not in GAS_COUPLINGS:
            raise ValueError(f'gas coupling must be one of {GAS_COUPLINGS}, not {coupling!r}')
        if o2_model not in O2_MODELS:
            raise ValueError(f'o2 model must be one of {O2_MODELS}, not {o2_model!r}')
        self.gas_lut = gas_lut
        self.wl = gas_lut.wl.values
        self.coef_abs_scat = coef_abs_scat
        self.coupling = coupling
        self.o2_model = o2_model
        self.ppld = ppld_file if isinstance(ppld_file, GasCoupling) else GasCoupling(ppld_file or GAS_COUPLING_PPLD_FILE)
        if not (self.ppld.table.form == 'ppld').all():
            raise ValueError('the coefficient table must be of form ppld')
        self.coupled = self.coupled_mask(self.wl) if coupling == 'path_length' else np.zeros(self.wl.size, bool)
        self._o2_wl_max = O2B_MAX if o2_model == 'lbl_o2b' else None
        self.o2_lbl = O2LineByLine(self.wl, wl_max=self._o2_wl_max) if o2_model != 'reptran' else None
        # windows on the grid, with the line-by-line O2 of the window when it has O2 lines
        self._windows = []
        for name, ok in self.masks(self.wl):
            if not ok.any():
                continue
            sub = None
            if self.o2_lbl is not None and ok.sum() > 1 and (self.o2_lbl.mask & ok).any():
                sub = O2LineByLine(self.wl[ok], wl_max=self._o2_wl_max)
            self._windows.append((name, ok, sub))

    # windows ------------------------------------------------------------------------------------
    def masks(self, wl, gas=''):
        '''``[(window, mask)]`` of the windows whose name starts with ``gas`` (all by default) on ``wl``
        (half-open intervals)'''
        wl = np.asarray(wl)
        return [(name, (wl >= lo) & (wl < hi)) for name, (lo, hi) in self.ppld.windows.items()
                if name.startswith(gas)]

    def coupled_mask(self, wl):
        '''wavelengths of ``wl`` inside a window'''
        wl = np.asarray(wl)
        out = np.zeros(wl.shape, dtype=bool)
        for lo, hi in self.ppld.windows.values():
            out |= (wl >= lo) & (wl < hi)
        return out

    def eta_s2(self, term, window, air_mass, aot550, h2o=None):
        r''':math:`\eta` and :math:`s^2` of a term in a window (:py:meth:`gasabs.GasCoupling.path_length`)'''
        return self.ppld.path_length(term, window, air_mass, aot550, h2o)

    # optical thicknesses (vertical) ------------------------------------------------------------
    def tau_uncoupled(self, to3c, tno2c, tch4c):
        '''O3, NO2 and CH4 (direct-beam air mass outside the windows)'''
        g = self.gas_lut
        return (g.o3 * to3c + g.no2 * tno2c + g.ch4 * tch4c).values

    def tau_background(self, pressure):
        r''':math:`(P/1000)[\tau_{CO} + \kappa(\tau_{CO_2} + \tau_{O_2} + \tau_{O_4})]`, the O2 lines of the
        line-by-line bands left out; :math:`\kappa` = 1 in the coupled windows'''
        g = self.gas_lut
        kappa = np.where(self.coupled, 1., self.coef_abs_scat)
        o2 = g.o2.values
        if self.o2_lbl is not None:
            o2 = np.where(self.o2_lbl.mask, 0., o2)
        return (g.co.values + kappa * (g.co2.values + o2 + g.o4.values)) * pressure / 1000

    def tau_water_vapor(self, tcwv):
        '''water vapour, ``tcwv`` in kg m-2'''
        return self.gas_lut.h2o.values * tcwv

    # transmittances -----------------------------------------------------------------------------
    @staticmethod
    def _o2_path_length(lbl, factor, eta, s2, tau_add):
        '''cell-averaged path-length transmittance of the O2 lines plus ``tau_add``, one path'''
        return lbl.transmittance_path_length(np.atleast_1d(factor), np.atleast_1d(eta), np.atleast_1d(s2),
                                             np.asarray(tau_add, dtype=float)[None, :])[0]

    def _direct(self, air_mass, pressure, tau):
        '''direct beam of the optical thickness ``tau`` and of the line-by-line O2 lines'''
        t = np.exp(-air_mass * tau)
        if self.o2_lbl is not None:
            t = t * self.o2_lbl.transmittance(air_mass * pressure / self.o2_lbl.p_ref)
        return t

    def _coupled(self, term, air_mass, pressure, tau, aot550, h2o, t):
        '''path-length model of ``term`` in the windows, for the optical thickness ``tau`` (and the O2 lines),
        in place in the direct-beam transmittance ``t``'''
        for name, ok, sub in self._windows:
            if not self.ppld.has(term, name):
                continue
            eta, s2 = self.eta_s2(term, name, air_mass, aot550, h2o)
            if sub is not None:
                t[ok] = self._o2_path_length(sub, air_mass * pressure / sub.p_ref, eta, s2, air_mass * tau[ok])
            else:
                t[ok] = path_length_transmittance(eta * air_mass * tau[ok], s2)
        return t

    def total(self, term, air_mass, pressure, to3c, tno2c, tch4c, tcwv, aot550=0.1):
        r'''
        Transmittance of all the gases for a term (``'dir'``, ``'atm'`` or ``'w'``), fine grid: direct beam
        :math:`\exp(-\bar M \tau)`, and, for the coupled terms in the windows, the path-length model of the total
        optical thickness :math:`\tau` of the channel (O2 lines averaged in each cell).

        :param air_mass: two-way air mass :math:`\bar M`
        :param pressure: surface pressure (hPa)
        :param to3c, tno2c, tch4c: columns of O3, NO2, CH4 (units of the gaseous LUT)
        :param tcwv: water vapour column (kg m-2)
        :param aot550: aerosol optical thickness at 550 nm
        '''
        tau = self.tau_uncoupled(to3c, tno2c, tch4c) + self.tau_background(pressure) + self.tau_water_vapor(tcwv)
        t = self._direct(air_mass, pressure, tau)
        if term == 'dir' or self.coupling == 'decoupled':
            return t
        return self._coupled(term, air_mass, pressure, tau, aot550, tcwv / 10., t)

    def total_table(self, term, air_mass, pressure, to3c, tno2c, tch4c, tcwv_values, aot550=0.1):
        ''':py:meth:`total` for several water vapour columns: DataArray (tcwv, wl)'''
        tcwv_values = np.asarray(tcwv_values, dtype=float)
        t = np.stack([self.total(term, air_mass, pressure, to3c, tno2c, tch4c, w, aot550) for w in tcwv_values])
        return xr.DataArray(t, coords={'tcwv': tcwv_values, 'wl': self.wl}, dims=('tcwv', 'wl'), name='Tg')

    def other_gases(self, term, air_mass, pressure, to3c, tno2c, tch4c, aot550=0.1, h2o=None):
        r'''
        Transmittance of the gases other than water vapour for a term (``'dir'``, ``'atm'`` or ``'w'``), fine
        grid (path-length model of their optical thickness in the windows for the coupled terms).

        :param h2o: water vapour column (g cm-2), for the coefficients
        '''
        tau = self.tau_uncoupled(to3c, tno2c, tch4c) + self.tau_background(pressure)
        t = self._direct(air_mass, pressure, tau)
        if term == 'dir' or self.coupling == 'decoupled':
            return t
        return self._coupled(term, air_mass, pressure, tau, aot550, h2o, t)

    def water_vapor(self, term, air_mass, tcwv, aot550=0.1):
        r'''
        Water vapour transmittance of a term on the fine grid, :math:`W` = ``tcwv`` (kg m-2) (path-length model
        of the water vapour optical thickness alone in the windows for the coupled terms).
        '''
        tau = self.tau_water_vapor(tcwv)
        t = np.exp(-air_mass * tau)
        if term != 'dir' and self.coupling == 'path_length':
            for name, ok, _ in self._windows:
                if not self.ppld.has(term, name):
                    continue
                eta, s2 = self.eta_s2(term, name, air_mass, aot550, tcwv / 10.)
                t[ok] = path_length_transmittance(eta * air_mass * tau[ok], s2)
        return t

    def water_vapor_table(self, term, air_mass, tcwv_values, aot550=0.1):
        ''':py:meth:`water_vapor` for several columns: DataArray (tcwv, wl)'''
        tcwv_values = np.asarray(tcwv_values, dtype=float)
        t = np.stack([self.water_vapor(term, air_mass, w, aot550) for w in tcwv_values])
        return xr.DataArray(t, coords={'tcwv': tcwv_values, 'wl': self.wl}, dims=('tcwv', 'wl'), name='Twv')
