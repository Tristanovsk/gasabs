'''
Direct gaseous transmittance (REPTRAN table, line-by-line O2) and the photon path-length transmittance of the
scattered light.

Extracted from ``radcalnet_oc.kernel`` (radcalnet_oc develop 5e5d1da, after v1.2.0), code unchanged apart from
the module paths and the default of ``o2_model`` (class attribute instead of the radcalnet_oc configuration).
'''

import numpy as np
import xarray as xr

from .files import O2_LBL_FILE

# absorption of O2: 'reptran' (REPTRAN fine table) or 'lbl' (line by line in the O2-B and O2-A bands)
O2_MODELS = ('reptran', 'lbl')
O2_MODEL = 'lbl'
# absorption of H2O: 'mean_tau' (exp(-m tau) of the mean optical thickness of each REPTRAN band, gaseous LUT) or
# 'representative' (average over the REPTRAN representative wavelengths, gasabs.H2OReptran)
H2O_MODELS = ('mean_tau', 'representative')
H2O_MODEL = 'mean_tau'
S2_MIN = 1e-4  # minimum relative variance of the photon path-length distribution


def path_length_transmittance(x, s2):
    r'''
    Transmittance for a Gamma distribution of the absorber optical paths of mean :math:`x` and relative variance
    :math:`s^2` (Laplace transform): :math:`(1 + s^2 x)^{-1/s^2}`, :math:`e^{-x}` when :math:`s^2 \to 0`.

    :param x: mean absorber optical path (:math:`\eta\, m\, \tau`)
    :param s2: relative variance of the distribution (clipped to ``S2_MIN``)
    '''
    s2 = np.maximum(s2, S2_MIN)
    return np.exp(-np.log1p(s2 * x) / s2)


def path_length_transmittance_mixture(x, eta, s2, f, eta_h, s2_h):
    r'''
    Transmittance for a mixture of two Gamma distributions of the absorber optical paths (form ``'ppld2'``):
    :math:`(1 - f)\, G(\eta\, x, s^2) + f\, G(\eta_h\, x, s_h^2)` with :math:`G` of
    :py:func:`~gasabs.path_length_transmittance`. The second, heavy-tailed distribution (:math:`s_h^2 \gg 1`) represents
    the photons scattered above most of the absorber: it keeps the path reflectance of the saturated cores
    (MSI B10, 1380 and 1880 nm), where a single Gamma distribution decays too fast.

    :param x: absorber optical path along the geometric air mass (:math:`m\, \tau`)
    :param eta: mean path ratio of the first distribution
    :param s2: relative variance of the first distribution
    :param f: weight of the second distribution (0-1)
    :param eta_h: mean path ratio of the second distribution
    :param s2_h: relative variance of the second distribution
    '''
    return (1 - f) * path_length_transmittance(eta * x, s2) + f * path_length_transmittance(eta_h * x, s2_h)


class Gases():
    '''
    Default parameters of the absorbing gases, used by :py:class:`~gasabs.GaseousTransmittance`.

    :ivar pressure: surface pressure (hPa), 1010 by default
    :ivar pressure_gas_ref: reference pressure of the background gases optical thickness (hPa)
    :ivar gas_tc: total column of each gas (kg m-2), keys ``'co2'``, ``'o2'``, ``'o4'``, ``'ch4'``,
        ``'no2'``, ``'o3'``, ``'h2o'``
    :ivar coef_abs_scat: scaling coefficient :math:`c_g` of the optical thickness of each gas (1 by default)
    '''

    def __init__(self):
        '''
        Set the default parameters.
        '''

        self.pressure = 1010
        self.pressure_gas_ref = 1000

        self.gas_tc = {'co2': 1,
                       'o2': 1,
                       'o4': 1,
                       'ch4': 1e-2,
                       'no2': 3e-6,
                       'o3': 6.5e-3,
                       'h2o': 30}
        self.coef_abs_scat = {'co2': 1.,
                              'o2': 1.,
                              'o4': 1.,
                              'ch4': 1.,
                              'no2': 1,
                              'o3': 1,
                              'h2o': 1.}


class O2LineByLine:
    r'''
    Line-by-line O2 transmittance in the O2-B (683-702 nm) and O2-A (755-775 nm) bands, averaged in the cells
    of a wavelength grid.

    The table ``o2_lbl_tau.nc`` of the package gives the vertical absorption optical thickness :math:`\tau_{O_2}`
    of O2 from the HITRAN lines (Voigt profiles, AFGL midlatitude summer profile, surface pressure
    :math:`P_{lbl}` = 1013 hPa, step 0.004 cm-1; built by ``scripts/make_o2_lbl_lut.py``). The lines are much
    narrower than the cells of the gaseous LUT (0.04-0.06 nm), so the transmittance of a path is averaged in
    each cell, :math:`\langle \exp(-f\,\tau_{O_2}) \rangle` with :math:`f = c_{O_2}\, m\, P/P_{lbl}`, rather than
    computed from a mean optical thickness. Paths combined in a product (e.g. Sun-surface-sensor) must therefore
    be computed with their total air mass, not as the product of one-way transmittances.

    :ivar mask: cells of the grid covered by the table (:py:class:`numpy.ndarray` of booleans)
    '''

    def __init__(self, wl, file=O2_LBL_FILE, block=32, wl_max=None):
        '''
        :param wl: wavelengths of the grid (nm), increasing
        :param file: line-by-line optical thickness table
        :param block: number of paths computed at once (memory: block x 187 502 values)
        :param wl_max: upper limit (nm) of the lines kept, e.g. 730 for the O2-B band only (None: O2-B and O2-A)
        '''
        with xr.open_dataarray(file) as tau:
            tau = tau.load()
        if wl_max is not None:
            tau = tau.where(tau.wl < wl_max, drop=True)
        self.p_ref = float(tau.attrs['surface_pressure'])
        self.attrs = tau.attrs
        wl = np.asarray(wl, dtype=float)
        edges = np.r_[wl[0] - (wl[1] - wl[0]) / 2, 0.5 * (wl[1:] + wl[:-1]), wl[-1] + (wl[-1] - wl[-2]) / 2]
        idx = np.digitize(tau.wl.values, edges) - 1
        ok = (idx >= 0) & (idx < len(wl))
        self.tau = tau.values.astype(float)[ok]
        idx = idx[ok]
        # the table wavelengths are increasing: the points of a cell are contiguous (no cell when the grid
        # does not cover the bands)
        self.starts = np.r_[0, np.flatnonzero(np.diff(idx)) + 1] if len(idx) else np.zeros(0, dtype=int)
        self.cells = idx[self.starts]
        self.counts = np.diff(np.r_[self.starts, len(idx)])
        self.mask = np.zeros(len(wl), dtype=bool)
        self.mask[self.cells] = True
        self.nwl = len(wl)
        self.block = block

    def transmittance(self, factor):
        r'''
        Cell-averaged transmittance :math:`\langle \exp(-f\,\tau_{O_2}) \rangle` (1 outside the bands).

        :param factor: :math:`f = c_{O_2}\, m\, P/P_{lbl}`, scalar or array
        :return: array of shape ``factor.shape + (len(wl),)``
        '''
        factor = np.asarray(factor, dtype=float)
        flat = factor.reshape(-1)
        out = np.ones((flat.size, self.nwl))
        for i in range(0, flat.size if len(self.cells) else 0, self.block):
            t = np.exp(-flat[i:i + self.block, None] * self.tau[None, :])
            out[i:i + self.block, self.cells] = np.add.reduceat(t, self.starts, axis=1) / self.counts
        return out.reshape(factor.shape + (self.nwl,))

    def transmittance_path_length(self, factor, eta, s2, tau_add):
        r'''
        Cell-averaged transmittance of the photon path-length model (:py:func:`path_length_transmittance`)
        for the O2 lines plus an absorption constant in each cell (other gases, REPTRAN):
        :math:`\langle (1 + s^2 \eta\, (\tau_c + f \tau_{O_2}))^{-1/s^2} \rangle` in the cells of the bands,
        :math:`(1 + s^2 \eta\, \tau_c)^{-1/s^2}` elsewhere.

        :param factor: :math:`f = c_{O_2}\, m\, P/P_{lbl}`, array of N paths
        :param eta: ratio of the mean path to the geometric path, N values
        :param s2: relative variance of the path distribution, N values
        :param tau_add: optical path of the other absorbers along the geometric path, array (N, len(wl))
        :return: array (N, len(wl))
        '''
        factor, eta, s2 = (np.asarray(v, dtype=float).reshape(-1) for v in (factor, eta, s2))
        tau_add = np.asarray(tau_add, dtype=float).reshape(factor.size, self.nwl)
        out = path_length_transmittance(eta[:, None] * tau_add, s2[:, None])
        if len(self.cells):
            point_cell = np.repeat(self.cells, self.counts)
            for i in range(0, factor.size, self.block):
                b = slice(i, i + self.block)
                x = eta[b, None] * (tau_add[b][:, point_cell] + factor[b, None] * self.tau[None, :])
                t = path_length_transmittance(x, s2[b, None])
                out[b, self.cells] = np.add.reduceat(t, self.starts, axis=1) / self.counts
        return out


class GaseousTransmittance(Gases):
    r'''
    Direct transmittance of the absorbing gases (see :doc:`/methods`).

    The transmittance of a gas :math:`g` of total column :math:`U_g` is
    :math:`T_g = \exp(-m\, c_g\, U_g\, \kappa_g(\lambda))`, with :math:`\kappa_g` the normalized
    optical thickness of the gaseous look-up table and :math:`m` the air mass of the path. The
    attributes ``pressure``, ``gas_tc`` and ``air_mass`` are set before calling
    :py:meth:`get_gaseous_transmittance`::

        gas_trans = GaseousTransmittance(lut.gas_lut)
        gas_trans.pressure = 1013.
        gas_trans.gas_tc['h2o'] = 25.        # kg m-2
        gas_trans.air_mass = 1 / mu0
        Tg = gas_trans.get_gaseous_transmittance()

    With ``o2_model='lbl'``, the O2 absorption of the O2-B and O2-A bands is computed line by line
    (:py:class:`O2LineByLine`) in place of the REPTRAN table, which is a band parameterization: used as a
    spectrum at sub-nanometre resolution, it makes these bands about twice too deep. Outside these bands
    REPTRAN is used for O2 too.

    With ``h2o_model='representative'``, the water-vapour transmittance is averaged over the REPTRAN
    representative wavelengths of each band (``gasabs.H2OReptran``) instead of
    :math:`\exp(-m\, c\, U\, \kappa)` of the mean optical thickness of the band, which absorbs too much where the
    lines saturate (940 nm band). In the cells of the line-by-line O2 bands (``o2_model='lbl'``) the mean optical
    thickness is kept, so that the sub-cell distributions of O2 and H2O are not combined; the water vapour
    absorbs little there. The coupling tables (:py:class:`~gasabs.GasCoupling`) do not depend on the H2O model:
    they were fitted on the SOS-ABS coupled simulations (CKD intervals), not on REPTRAN.
    '''
    #: absorption of O2 when ``o2_model`` is None
    DEFAULT_O2_MODEL = O2_MODEL
    #: absorption of H2O when ``h2o_model`` is None
    DEFAULT_H2O_MODEL = H2O_MODEL

    def __init__(self,
                 gas_lut: xr.DataArray,
                 zenith_angle=0,
                 o2_model=None,
                 h2o_model=None
                 ):
        r'''
        :param gas_lut: look-up table of the normalized absorption optical thickness of the gases
            (:py:class:`xarray.Dataset`, e.g. ``LUT().gas_lut``)
        :param zenith_angle: zenith angle of the path (solar or viewing, deg), used to set the air mass
            :math:`m = 1/\cos\theta`
        :param o2_model: absorption of O2, ``'reptran'`` or ``'lbl'`` (line by line in the O2-B and O2-A
            bands); by default :py:attr:`DEFAULT_O2_MODEL` (``'lbl'``)
        :param h2o_model: absorption of H2O, ``'mean_tau'`` (mean optical thickness of each REPTRAN band) or
            ``'representative'`` (REPTRAN representative wavelengths, ``gasabs.H2OReptran``); by default
            ``DEFAULT_H2O_MODEL`` (``'mean_tau'``)
        '''
        Gases.__init__(self)
        self.air_mass = 1. / np.cos(np.radians(zenith_angle))
        self.gas_lut = gas_lut
        self.o2_model = self.DEFAULT_O2_MODEL if o2_model is None else o2_model
        if self.o2_model not in O2_MODELS:
            raise ValueError(f'o2_model must be one of {O2_MODELS}, not {self.o2_model!r}')
        self.h2o_model = self.DEFAULT_H2O_MODEL if h2o_model is None else h2o_model
        if self.h2o_model not in H2O_MODELS:
            raise ValueError(f'h2o_model must be one of {H2O_MODELS}, not {self.h2o_model!r}')
        self._o2_lbl = None
        self._h2o_rep = None
        self._windows = {}

    @property
    def o2_lbl(self):
        '''Line-by-line O2 on the wavelengths of the gaseous LUT (:py:class:`O2LineByLine`, loaded once).'''
        if self._o2_lbl is None:
            self._o2_lbl = O2LineByLine(self.gas_lut.wl.values)
        return self._o2_lbl

    @property
    def h2o_rep(self):
        '''Water vapour at the REPTRAN representative wavelengths on the wavelengths of the gaseous LUT
        (``gasabs.H2OReptran``, loaded once).'''
        if self._h2o_rep is None:
            from .h2o import H2OReptran
            self._h2o_rep = H2OReptran(self.gas_lut.wl.values)
        return self._h2o_rep

    @property
    def h2o_rep_mask(self):
        '''Cells where ``h2o_model='representative'`` applies: covered by ``h2o_rep``, outside the
        line-by-line O2 bands (``o2_model='lbl'``); none with ``h2o_model='mean_tau'``.'''
        if self.h2o_model != 'representative':
            return np.zeros(self.gas_lut.wl.size, dtype=bool)
        mask = self.h2o_rep.mask.copy()
        if self.o2_model == 'lbl':
            mask &= ~self.o2_lbl.mask
        return mask

    def Tgas_h2o_representative(self):
        r'''
        Water-vapour transmittance at the REPTRAN representative wavelengths (``gasabs.H2OReptran``) for
        the column :math:`c_{H_2O}\, U_{H_2O}` and the air mass of the object, in the cells of
        ``h2o_rep_mask`` (1 elsewhere).

        :return: :py:class:`xarray.DataArray` with the dimensions of ``air_mass`` and ``gas_tc['h2o']``
            followed by ``wl``
        '''
        h2o = self.h2o_rep
        column = self.coef_abs_scat['h2o'] * self.gas_tc['h2o']
        args = []
        for x in (column, self.air_mass):
            if not isinstance(x, xr.DataArray):
                if np.ndim(x) > 0:
                    raise ValueError('air_mass and gas_tc["h2o"] must be scalars or xarray.DataArray with '
                                     'h2o_model="representative"')
                x = xr.DataArray(float(x))
            args.append(x)
        t = xr.apply_ufunc(lambda w, m: h2o.transmittance(w, m), *args, output_core_dims=[['wl']])
        t = t.assign_coords(wl=self.gas_lut.wl)
        return t.where(xr.DataArray(self.h2o_rep_mask, coords={'wl': self.gas_lut.wl}, dims='wl'), 1.)

    def Tgas_background(self):
        '''
        Direct transmittance of the background gases (:math:`CO`, :math:`CO_2`, :math:`O_2`, :math:`O_4`),
        with their optical thickness scaled by the ratio of the surface pressure to the reference pressure.

        :return: transmittance at the wavelengths of the gaseous LUT (also stored in ``Tg_bg``)
        '''
        gl = self.gas_lut
        o2 = gl.o2
        if self.o2_model == 'lbl':
            # O2-B and O2-A computed line by line (Tgas_o2_lbl)
            o2 = o2.where(~xr.DataArray(self.o2_lbl.mask, coords={'wl': gl.wl}, dims='wl'), 0.)
        self.ot_air = self.pressure / self.pressure_gas_ref * \
                      (gl.co + self.coef_abs_scat['co2'] * gl.co2 +
                       self.coef_abs_scat['o2'] * o2 +
                       self.coef_abs_scat['o4'] * gl.o4)
        self.Tg_bg = np.exp(- self.air_mass * self.ot_air)
        return self.Tg_bg

    def Tgas_o2_lbl(self):
        r'''
        Line-by-line transmittance of O2 in the O2-B and O2-A bands (1 elsewhere), averaged in the cells of
        the gaseous LUT, for the air mass and the surface pressure of the object (see
        :py:class:`O2LineByLine`).

        :return: transmittance at the wavelengths of the gaseous LUT, :py:class:`xarray.DataArray` with the
            dimensions of ``air_mass`` and ``pressure`` followed by ``wl``
        '''
        lbl = self.o2_lbl
        factor = self.coef_abs_scat['o2'] * self.air_mass * self.pressure / lbl.p_ref
        wl = self.gas_lut.wl
        if isinstance(factor, xr.DataArray):
            return xr.apply_ufunc(lbl.transmittance, factor, output_core_dims=[['wl']]).assign_coords(wl=wl)
        factor = np.asarray(factor, dtype=float)
        if factor.ndim > 0:
            raise ValueError('air_mass and pressure must be scalars or xarray.DataArray with o2_model="lbl"')
        return xr.DataArray(lbl.transmittance(factor), coords={'wl': wl}, dims='wl')

    def Tgas(self,
             gas_name,
             ):
        '''
        Direct transmittance of one absorbing gas, at the full spectral resolution of the gaseous LUT.

        :param gas_name: name of the gas: ``'h2o'``, ``'o3'``, ``'no2'`` or ``'ch4'``
        :return: transmittance at the wavelengths of the gaseous LUT
        '''

        ot = self.coef_abs_scat[gas_name] * self.gas_tc[gas_name] * self.gas_lut[gas_name]
        Tg = np.exp(- self.air_mass * ot)
        if gas_name == 'h2o' and self.h2o_model == 'representative':
            mask = xr.DataArray(self.h2o_rep_mask, coords={'wl': self.gas_lut.wl}, dims='wl')
            Tg = xr.where(mask, self.Tgas_h2o_representative(), Tg).transpose(*Tg.dims)
        return Tg

    def get_gaseous_transmittance(self,
                                  gases=['ch4', 'no2', 'o3', 'h2o'],
                                  background=True,
                                  o2_lbl=True):
        '''
        Total direct transmittance of the absorbing gases, product of the transmittance of each gas.

        :param gases: names of the variable gases to include
        :param background: if True, include the background gases (:py:meth:`Tgas_background`); with
            ``o2_model='lbl'`` also the line-by-line O2 bands (:py:meth:`Tgas_o2_lbl`)
        :param o2_lbl: if False, leave out the line-by-line O2 bands (with ``o2_model='lbl'``)
        :return: transmittance at the wavelengths of the gaseous LUT
        '''

        first = True
        for gas_name in gases:
            if first:
                Tg_tot = self.Tgas(gas_name)
                first = False
            else:
                Tg_tot = Tg_tot * self.Tgas(gas_name)

        if background:
            Tg_tot = Tg_tot * self.Tgas_background()
            if self.o2_model == 'lbl' and o2_lbl:
                Tg_tot = Tg_tot * self.Tgas_o2_lbl()

        return Tg_tot

    def get_optical_path(self, gases=('h2o',)):
        r'''
        Absorber optical path :math:`m\, \tau` of the given gases and of the background gases (O2 of the
        REPTRAN table) along ``air_mass``: :math:`-\ln T_g(m)` without its underflow in the saturated channels.

        :return: optical path at the wavelengths of the gaseous LUT
        '''
        self.Tgas_background()
        ot = self.ot_air
        for g in gases:
            ot = ot + self.coef_abs_scat[g] * self.gas_tc[g] * self.gas_lut[g]
        return self.air_mass * ot

    def get_path_length_transmittance(self, air_mass, eta, s2, gases=('h2o',), mixture=None):
        r'''
        Transmittance of the given gases and of the background gases for the photon path-length model,
        channel by channel: :math:`(1 + s^2 \eta\, \tau)^{-1/s^2}` with :math:`\tau = -\ln T_g(m)` the optical
        path of the channel along the geometric air mass (a REPTRAN channel is a single exponential); with
        ``o2_model='lbl'``, averaged over the O2 lines of each cell (:py:meth:`O2LineByLine.transmittance_path_length`).

        :param air_mass: geometric air mass :math:`m`
        :param eta: ratio of the mean absorber path to the geometric one
        :param s2: relative variance of the path distribution
        :param gases: variable gases included
        :param mixture: ``(f, eta_h, s2_h)`` of the second path distribution (form ``'ppld2'``,
            :py:func:`path_length_transmittance_mixture`); None: single distribution
        :return: transmittance at the wavelengths of the gaseous LUT

        With ``h2o_model='representative'`` and ``'h2o'`` in ``gases``, the cells of ``h2o_rep_mask`` are
        averaged over the REPTRAN representative wavelengths of H2O, the optical path of the other gases added
        (``H2OReptran.transmittance_path_length``).
        '''
        out = self._path_length_mean_tau(air_mass, eta, s2, gases, mixture)
        if self.h2o_model != 'representative' or 'h2o' not in gases or not self.h2o_rep_mask.any():
            return out
        return self._path_length_h2o_representative(out, air_mass, eta, s2, gases, mixture)

    def _paths(self, tau, *args):
        '''broadcast of per-path parameters against the optical path ``tau`` (dims ..., wl): dims, the parameters
        as arrays on those dims, and ``tau`` on (dims, wl)'''
        args = [x if isinstance(x, xr.DataArray) else xr.DataArray(x) for x in args]
        ref = xr.broadcast(tau.isel(wl=0, drop=True), *args)[0]
        dims = list(ref.dims)
        arrays = [x.broadcast_like(ref).transpose(*dims) for x in args]
        return dims, arrays, tau.broadcast_like(ref).transpose(*dims, 'wl')

    def _path_length_h2o_representative(self, out, air_mass, eta, s2, gases, mixture):
        '''cells of h2o_rep_mask of the path-length transmittance ``out``, with the representative H2O'''
        self.air_mass = air_mass
        tau_other = self.get_optical_path(gases=[g for g in gases if g != 'h2o'])
        column = self.coef_abs_scat['h2o'] * self.gas_tc['h2o']
        # (weight, eta, s2) of each Gamma distribution of the paths (two for the form ppld2)
        dists = [(1., eta, s2)] if mixture is None else [(1 - mixture[0], eta, s2), tuple(mixture)]
        dims, arrays, tau_other = self._paths(tau_other, column, air_mass, *[x for d in dists for x in d])
        w, m, *rest = (a.values.reshape(-1) for a in arrays)
        n = w.size
        tau_flat = tau_other.values.reshape(n, -1)
        t = sum(weight[:, None] * self.h2o_rep.transmittance_path_length(w, m, e, v, tau_add=tau_flat)
                for weight, e, v in zip(rest[0::3], rest[1::3], rest[2::3]))
        mask = self.h2o_rep_mask
        out = out.broadcast_like(tau_other).transpose(*dims, 'wl').copy()
        data = out.values.reshape(n, -1)
        data[:, mask] = t[:, mask]
        return out.copy(data=data.reshape(out.shape))

    def _path_length_mean_tau(self, air_mass, eta, s2, gases, mixture):
        '''path-length transmittance from the mean optical thickness of the channels (and the O2 lines)'''
        self.air_mass = air_mass
        tau = self.get_optical_path(gases=gases)
        if mixture is not None:
            if self.o2_model == 'lbl' and self.o2_lbl.mask.any():
                raise NotImplementedError('form ppld2 in a window with line-by-line O2')
            return path_length_transmittance_mixture(tau, eta, s2, *mixture)
        if self.o2_model != 'lbl' or not self.o2_lbl.mask.any():
            return path_length_transmittance(eta * tau, s2)
        lbl = self.o2_lbl
        factor = self.coef_abs_scat['o2'] * self.air_mass * self.pressure / lbl.p_ref
        args = [x if isinstance(x, xr.DataArray) else xr.DataArray(x) for x in (factor, eta, s2)]
        ref = xr.broadcast(tau.isel(wl=0, drop=True), *args)[0]
        dims = list(ref.dims)
        f, e, v = (x.broadcast_like(ref).transpose(*dims) for x in args)
        tau = tau.broadcast_like(ref).transpose(*dims, 'wl')
        out = lbl.transmittance_path_length(f.values, e.values, v.values, tau.values)
        return tau.copy(data=out.reshape(tau.shape))

    # gases whose transmittance is corrected by GasCoupling (with the background gases: O2, O4, CO2, CO);
    # O3 and NO2, mostly above the scatterers, and CH4 keep the direct-beam air mass
    COUPLED_GASES = ['h2o']
    UNCOUPLED_GASES = ['ch4', 'no2', 'o3']

    def _window(self, wl_min, wl_max):
        """GaseousTransmittance on the wavelengths of an absorption window (built once)."""
        key = (wl_min, wl_max)
        if key not in self._windows:
            self._windows[key] = type(self)(self.gas_lut.sel(wl=slice(wl_min, wl_max)),
                                            o2_model=self.o2_model, h2o_model=self.h2o_model)
        return self._windows[key]

    def get_coupled_transmittance(self, air_mass, term, aot550, coupling):
        r'''
        Effective gaseous transmittance of a term of the signal, with the absorption-scattering coupling.

        In each absorption window of ``coupling``, the transmittance of the water vapour and of the background
        gases (O2...) is corrected as given by ``coupling``: photon path-length model channel by channel
        (form ``'ppld'``, :py:meth:`get_path_length_transmittance`), or effective air mass :math:`\eta\, m` or
        single-scattering blend at the resolution of the fit (:py:meth:`GasCoupling.correction`), with the
        water vapour column ``gas_tc['h2o']``;
        elsewhere, and for the other gases, the air mass :math:`m` is used, as in
        :py:meth:`get_gaseous_transmittance`. ``pressure`` and ``gas_tc`` are set before the call.

        :param air_mass: geometric air mass :math:`m` of the term
        :param term: ``'atm'``, ``'w'`` or ``'Ed'`` (see :py:class:`GasCoupling`)
        :param aot550: aerosol optical thickness at 550 nm
        :param coupling: :py:class:`GasCoupling` object
        :return: transmittance at the wavelengths of the gaseous LUT
        '''
        self.air_mass = air_mass
        Tg = self.get_gaseous_transmittance()
        h2o = self.gas_tc['h2o'] / 10.  # kg m-2 -> g cm-2
        parts = []
        for name, (wl_min, wl_max) in coupling.windows.items():
            sub = self._window(wl_min, wl_max)
            sub.pressure, sub.pressure_gas_ref = self.pressure, self.pressure_gas_ref
            sub.gas_tc, sub.coef_abs_scat = self.gas_tc, self.coef_abs_scat
            sub.air_mass = air_mass
            Tg_other = sub.get_gaseous_transmittance(gases=self.UNCOUPLED_GASES, background=False)

            def Tg_coupled_of(m, sub=sub):
                sub.air_mass = m
                return sub.get_gaseous_transmittance(gases=self.COUPLED_GASES, background=True)

            if coupling.form(term, name) == 'ppld':
                eta, s2 = coupling.path_length(term, name, air_mass, aot550, h2o)
                Tg_coupled = sub.get_path_length_transmittance(air_mass, eta, s2, gases=self.COUPLED_GASES)
            elif coupling.form(term, name) == 'ppld2':
                eta, s2, *mix = coupling.path_length_mixture(term, name, air_mass, aot550, h2o)
                Tg_coupled = sub.get_path_length_transmittance(air_mass, eta, s2, gases=self.COUPLED_GASES,
                                                               mixture=mix)
            else:
                Tg_coupled = coupling.correction(term, name, Tg_coupled_of, air_mass, aot550, h2o)
            parts.append(Tg_other * Tg_coupled)
        self.air_mass = air_mass
        if not parts:
            return Tg
        out = xr.concat(parts, 'wl')
        # contiguous windows share their boundary channel (inclusive selection): keep the first window
        out = out.isel(wl=~out.get_index('wl').duplicated()).combine_first(Tg)
        return out.transpose(*[d for d in Tg.dims if d in out.dims], ...)
