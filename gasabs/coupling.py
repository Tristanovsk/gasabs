'''
Coupling of the gaseous absorption with the scattering, per absorption window and term of the signal
(tables fitted on SOS-ABS coupled simulations).

Extracted from ``radcalnet_oc.kernel`` (radcalnet_oc develop 5e5d1da, after v1.2.0), code unchanged apart from
the module paths.
'''

import numpy as np
import pandas as pd
import xarray as xr

from .files import GAS_COUPLING_ETA_FILE as GAS_COUPLING_FILE, GAS_COUPLING_PPLD_FILE
from .transmittance import S2_MIN


class GasCoupling:
    r'''
    Gaseous transmittance of the scattered light, per absorption window: coupling of the absorption with
    the scattering.

    The transmittance :math:`T_g(m)` of the direct beam is exact for the direct light only. The photons
    scattered by the molecules and aerosols above the absorbers shortcut part of the path (less absorption
    for the path reflectance, especially for the water vapour, in the lowest kilometres), while the skylight
    reaching the surface has longer paths than the direct beam (more absorption for the water-leaving term
    and the irradiance). The table ``gasabs/data/gas_coupling_eta.csv``, fitted on coupled
    absorption-scattering simulations (SOS-ABS, correlated k; ``scripts/sos_abs_coupling``), gives for each
    window and term a coefficient

    .. math:: c = c_0 + c_1\,(m - 2) + c_2\,(\tau_{550} - 0.1) + c_3 \ln(U / 2\,\mathrm{g\,cm^{-2}})
       + c_4\, \tau_g

    used in one of two forms (column ``form``):

    * ``'eta'``: effective air mass, :math:`T = T_g(\eta\, m)` with :math:`\eta = c`;
    * ``'blend'``: single-scattering blend, :math:`T = T_g(m)^{1-k}\, T_{ss}^{\,k}` with :math:`k = c` and
      :math:`T_{ss} = (1 - T_g(m)) / (-\ln T_g(m))`, the transmittance seen in single scattering by the light
      scattered uniformly along the absorber column (effective air mass :math:`m/2` for a weak absorption,
      less when the absorption saturates).

    The terms are ``'atm'`` (path reflectance, :math:`m = 1/\mu_0 + 1/\mu_v`), ``'w'`` (water-leaving term,
    same :math:`m`) and ``'Ed'`` (downwelling irradiance, :math:`m = 1/\mu_0`); :math:`U` is the water vapour
    column (:math:`c_3 = 0` in the O2 windows) and :math:`\tau_g = -\ln \bar T_g(m)` the absorption strength
    at the resolution of the fit (blend form only). :math:`m`, :math:`\tau_{550}`, :math:`U` and
    :math:`\tau_g` are clipped to the ranges of the simulations.

    :ivar table: :py:class:`pandas.DataFrame` of the coefficients (columns ``window``, ``wl_min``,
        ``wl_max``, ``term``, ``form``, ``c0``-``c4``, ``m_min``, ``m_max``, ``aot_min``, ``aot_max``,
        ``h2o_min``, ``h2o_max``, ``tau_max``; ``h2o`` in g cm-2)
    '''
    TERMS = ('atm', 'w', 'Ed')
    FORMS = ('eta', 'blend', 'ppld', 'ppld2')
    H2O_REF = 2.  # g cm-2
    RESOLUTION = 5.  # cm-1, spectral resolution of the transmittances of the fit (CKD intervals)

    def __init__(self, file=GAS_COUPLING_FILE, resolution=RESOLUTION):
        '''
        :param file: table of the coefficients, file or :py:class:`pandas.DataFrame`
        :param resolution: spectral resolution (cm-1) at which the correction is computed (see
            :py:meth:`correction`); None: channel by channel (not consistent with the fit for the
            saturated channels of a fine table, for tests only)
        '''
        self.resolution = resolution
        import pandas as pd
        if isinstance(file, pd.DataFrame):
            table = file.copy()
        else:
            with open(file) as f:
                table = pd.read_csv(f, comment='#')
        # defaults of the tables without H2O term or form (first version)
        defaults = {'form': 'eta', 'c3': 0., 'c4': 0., 'h2o_min': self.H2O_REF, 'h2o_max': self.H2O_REF,
                    'tau_max': np.inf, 's0': 0., 's1': 0., 's2': 0., 's3': 0.,
                    'f0': -np.inf, 'f1': 0., 'f2': 0., 'f3': 0., 'eh0': 0., 'eh1': 0., 'sh0': 1., 'sh1': 0.}
        for k, v in defaults.items():
            if k not in table:
                table[k] = v
        if not table.form.isin(self.FORMS).all():
            raise ValueError(f'form must be one of {self.FORMS}')
        self.table = table
        self._rows = {}
        self._rows_table = None

    @property
    def windows(self):
        '''Absorption windows, dict ``{name: (wl_min, wl_max)}`` (nm).'''
        t = self.table.drop_duplicates('window')
        return {r.window: (float(r.wl_min), float(r.wl_max)) for r in t.itertuples()}

    def row(self, term, window):
        '''Coefficients of a term and a window (:py:class:`pandas.Series`).'''
        if term not in self.TERMS:
            raise ValueError(f'term must be one of {self.TERMS}, not {term!r}')
        # rows cached (per-pixel calls of the processors); the cache follows a replacement of ``table``
        if self._rows_table is not self.table:
            self._rows, self._rows_table = {}, self.table
        key = (term, window)
        if key not in self._rows:
            r = self.table[(self.table.window == window) & (self.table.term == term)]
            self._rows[key] = r.iloc[0] if len(r) == 1 else len(r)
        r = self._rows[key]
        if not isinstance(r, pd.Series):
            raise KeyError(f'no coefficients for window {window!r} and term {term!r}' if r == 0 else
                           f'{r} rows for window {window!r} and term {term!r}')
        return r

    def has(self, term, window):
        '''True if the table has coefficients for ``term`` in ``window``.'''
        try:
            self.row(term, window)
        except KeyError:
            return False
        return True

    def form(self, term, window):
        '''Form of the correction of a term in a window, ``'eta'`` or ``'blend'``.'''
        return self.row(term, window).form

    def coefficient(self, term, window, air_mass, aot550, h2o=None, tau=None):
        r'''
        Coefficient :math:`c` of a term: :math:`\eta` (form ``'eta'``) or :math:`k` (form ``'blend'``).

        :param term: ``'atm'``, ``'w'`` or ``'Ed'``
        :param window: name of the absorption window (see :py:attr:`windows`)
        :param air_mass: geometric air mass :math:`m` of the term
        :param aot550: aerosol optical thickness at 550 nm
        :param h2o: water vapour column (g cm-2); None: 2 g cm-2
        :param tau: absorption strength :math:`\tau_g = -\ln \bar T_g(m)` (blend form); None: 0
        :return: broadcast of ``air_mass``, ``aot550``, ``h2o`` and ``tau``
        '''
        r = self.row(term, window)
        m = np.clip(air_mass, r.m_min, r.m_max)
        aot = np.clip(aot550, r.aot_min, r.aot_max)
        out = r.c0 + r.c1 * (m - 2) + r.c2 * (aot - 0.1)
        if r.c3 != 0 and h2o is not None:
            out = out + r.c3 * np.log(np.clip(h2o, r.h2o_min, r.h2o_max) / self.H2O_REF)
        if r.c4 != 0 and tau is not None:
            out = out + r.c4 * np.clip(tau, 0., r.tau_max)
        return out

    def path_length(self, term, window, air_mass, aot550, h2o=None):
        r'''
        Parameters of the photon path-length model (form ``'ppld'``): ratio :math:`\eta` of the mean absorber path
        to the geometric one (coefficients ``c0``-``c3``) and relative variance :math:`s^2` of the path
        distribution (coefficients ``s0``-``s3``), both linear in :math:`m - 2`, :math:`\tau_{550} - 0.1` and
        :math:`\ln(U/2)`.

        :return: ``(eta, s2)``, broadcast of ``air_mass``, ``aot550`` and ``h2o``
        '''
        r = self.row(term, window)
        m = np.clip(air_mass, r.m_min, r.m_max)
        aot = np.clip(aot550, r.aot_min, r.aot_max)
        lu = 0. if h2o is None else np.log(np.clip(h2o, r.h2o_min, r.h2o_max) / self.H2O_REF)
        eta = r.c0 + r.c1 * (m - 2) + r.c2 * (aot - 0.1) + r.c3 * lu
        s2 = r.s0 + r.s1 * (m - 2) + r.s2 * (aot - 0.1) + r.s3 * lu
        return eta, np.maximum(s2, S2_MIN)

    def path_length_mixture(self, term, window, air_mass, aot550, h2o=None):
        r'''
        Parameters of the two-distribution photon path-length model (form ``'ppld2'``, see
        :py:func:`path_length_transmittance_mixture`): :math:`\eta` and :math:`s^2` as in :py:meth:`path_length`,
        the weight :math:`f = 1 / (1 + e^{-l})` with :math:`l` linear in :math:`m - 2`, :math:`\tau_{550} - 0.1` and
        :math:`\ln(U/2)` (coefficients ``f0``-``f3``), and :math:`\eta_h`, :math:`s_h^2` linear in
        :math:`\tau_{550} - 0.1` (``eh0``, ``eh1``, ``sh0``, ``sh1``).

        :return: ``(eta, s2, f, eta_h, s2_h)``, broadcast of ``air_mass``, ``aot550`` and ``h2o``
        '''
        eta, s2 = self.path_length(term, window, air_mass, aot550, h2o)
        r = self.row(term, window)
        m = np.clip(air_mass, r.m_min, r.m_max)
        aot = np.clip(aot550, r.aot_min, r.aot_max)
        lu = 0. if h2o is None else np.log(np.clip(h2o, r.h2o_min, r.h2o_max) / self.H2O_REF)
        f = 1 / (1 + np.exp(-(r.f0 + r.f1 * (m - 2) + r.f2 * (aot - 0.1) + r.f3 * lu)))
        eta_h = np.maximum(r.eh0 + r.eh1 * (aot - 0.1), 1e-4)
        s2_h = np.maximum(r.sh0 + r.sh1 * (aot - 0.1), 1e-3)
        return eta, s2, f, eta_h, s2_h

    def eta(self, term, window, air_mass, aot550, h2o=None):
        r'''Ratio :math:`\eta` of the effective to the geometric air mass (form ``'eta'``, see
        :py:meth:`coefficient`).'''
        if self.form(term, window) != 'eta':
            raise ValueError(f'{term} in {window}: form {self.form(term, window)!r}, not eta')
        return self.coefficient(term, window, air_mass, aot550, h2o)

    @staticmethod
    def smooth(T, resolution=RESOLUTION):
        r'''
        Running mean of a transmittance over ``resolution`` (cm-1) in wavenumber, weighted by the widths
        of the cells of the wavelength grid: transmittance of the intervals of the CKD simulations on which
        the coefficients are fitted.

        :param T: :py:class:`xarray.DataArray` with a ``wl`` dimension (nm, increasing)
        '''
        wl = T.wl.values
        edges = np.r_[wl[0] - (wl[1] - wl[0]) / 2, 0.5 * (wl[1:] + wl[:-1]), wl[-1] + (wl[-1] - wl[-2]) / 2]
        dw = np.diff(edges)
        nu = 1e7 / wl
        lo = np.searchsorted(wl, 1e7 / (nu + resolution / 2), side='left')
        hi = np.searchsorted(wl, 1e7 / (nu - resolution / 2), side='right')
        dims = [d for d in T.dims if d != 'wl'] + ['wl']
        x = T.transpose(*dims)
        c = np.concatenate([np.zeros(x.shape[:-1] + (1,)), np.cumsum(x.values * dw, axis=-1)], axis=-1)
        w = np.r_[0, np.cumsum(dw)]
        mean = (c[..., hi] - c[..., lo]) / (w[hi] - w[lo])
        return x.copy(data=mean).transpose(*T.dims)

    def correction(self, term, window, Tg_of_m, air_mass, aot550, h2o=None):
        r'''
        Effective transmittance of a term in a window.

        The coefficients are fitted on the transmittances of 5 cm-1 intervals, much less saturated than the
        channels of a fine table (REPTRAN, line by line): applied channel by channel, the blend would
        over-correct the saturated channels. The correction is therefore computed on the transmittances
        smoothed to the resolution of the fit, :math:`\bar T = \langle T_g \rangle_{5\,cm^{-1}}`, and applied
        to each channel so as to keep the interval means, by scaling the absorptance when the absorption
        decreases (path reflectance) and the transmittance when it increases:

        .. math:: T = 1 - (1 - T_g(m))\, \frac{1 - \bar T^{model}}{1 - \bar T(m)} \quad \text{or} \quad
           T = T_g(m)\, \frac{\bar T^{model}}{\bar T(m)},

        with :math:`\bar T^{model} = \langle T_g(\eta m) \rangle` (form ``'eta'``) or
        :math:`\bar T(m)^{1-k}\, T_{ss}(\bar T(m))^k` (form ``'blend'``, :math:`k` with
        :math:`\tau_g = -\ln \bar T(m)`). The band average of the corrected
        transmittance is then that of the simulations whatever the resolution of the table.

        :param term: ``'atm'``, ``'w'`` or ``'Ed'``
        :param window: name of the absorption window
        :param Tg_of_m: function of the air mass returning the transmittance of the coupled gases on the
            wavelengths of the window
        :param air_mass: geometric air mass :math:`m`
        :param aot550: aerosol optical thickness at 550 nm
        :param h2o: water vapour column (g cm-2)
        :return: corrected transmittance of the coupled gases
        '''
        T0 = Tg_of_m(air_mass)
        eta_form = self.form(term, window) == 'eta'
        if eta_form:
            c = self.coefficient(term, window, air_mass, aot550, h2o)
        if self.resolution is None:
            if eta_form:
                return Tg_of_m(c * air_mass)
            c = self.coefficient(term, window, air_mass, aot550, h2o, tau=-np.log(T0))
            return T0 ** (1 - c) * self.single_scattering(T0) ** c
        T0s = self.smooth(T0, self.resolution)
        if eta_form:
            Ts = self.smooth(Tg_of_m(c * air_mass), self.resolution)
        else:
            c = self.coefficient(term, window, air_mass, aot550, h2o, tau=-np.log(T0s))
            Ts = T0s ** (1 - c) * self.single_scattering(T0s) ** c
        # less absorption (path reflectance): absorptance scaled, T0 <= T <= 1; more absorption (water-leaving
        # term, irradiance): transmittance scaled, 0 <= T <= T0; both keep the interval means
        less = Ts >= T0s
        absorptance = ((1 - Ts) / (1 - T0s)).where(T0s < 1., 1.)
        factor = (Ts / T0s).where(T0s > 1e-300, 1.)
        return xr.where(less, 1 - (1 - T0) * absorptance, T0 * factor)

    @staticmethod
    def single_scattering(Tg):
        r'''
        :math:`T_{ss} = (1 - T_g) / (-\ln T_g)`, transmittance averaged over the absorber amounts
        :math:`x\, \tau m` for :math:`x` uniform in [0, 1] (1 for :math:`T_g = 1`).
        '''
        tau = -np.log(Tg)
        small = tau < 1e-12
        return xr.where(small, 1., -np.expm1(-tau) / xr.where(small, 1., tau))
