'''
Water-vapour transmittance at the REPTRAN representative wavelengths (table ``h2o_reptran_fine.nc``).

The optical thickness of H2O of the gaseous LUT (``lut_abs_opt_thickness_normalized.nc``) is one value per REPTRAN
fine band (about 1 cm-1); ``exp(-m tau)`` of that mean absorbs too much where the lines saturate (940 nm band:
absorbed fraction of Sentinel-2 B9 +5 %, B8 +17 %; the column that gives the transmittance is 0.7-0.9 times the
true one). :py:class:`H2OReptran` averages the transmittance over the representative wavelengths of each band with
the REPTRAN weights, as libRadtran does, then over the bands that fall in each cell of a wavelength grid.
'''

import numpy as np
import xarray as xr

from .files import H2O_REPTRAN_FILE
from .transmittance import path_length_transmittance


class H2OReptran:
    r'''
    Cell-averaged water-vapour transmittance from the REPTRAN representative wavelengths.

    For a column :math:`W` (kg m-2) and an air mass :math:`m`, the transmittance of a REPTRAN band is
    :math:`\sum_i w_i \exp(-m\, W\, k_i(W))` over its points :math:`i` (weights :math:`w_i`, absorption per unit
    column :math:`k_i(W)` interpolated linearly in :math:`\ln W` between the columns of the table, clipped to
    their range; the dependence on :math:`W` is the self broadening). The transmittance of a cell of the grid
    is the mean over the REPTRAN bands whose centre falls in it. As for :py:class:`~gasabs.O2LineByLine`,
    the transmittance of a path that is a product of one-way paths must be computed with the total air mass.

    :ivar mask: cells of the grid that contain at least one REPTRAN band
    :ivar tcwv_range: range of the columns of the table (kg m-2)
    '''

    def __init__(self, wl, file=H2O_REPTRAN_FILE, block=64):
        '''
        :param wl: wavelengths of the grid (nm), increasing; the cells are bounded by the mid-points. A cell
            without REPTRAN band centre (grid finer than the bands, about 0.09 nm at 940 nm) takes the band
            nearest to its wavelength; the cells beyond the first and last bands are not covered
        :param file: table of the package (``h2o_reptran_fine.nc``)
        :param block: number of paths computed at once (memory: block x 35 900 values)
        '''
        with xr.open_dataset(file) as ds:
            ds = ds.load()
        self.attrs = ds.attrs
        wl = np.asarray(wl, dtype=float)
        edges = np.r_[wl[0] - (wl[1] - wl[0]) / 2, 0.5 * (wl[1:] + wl[:-1]), wl[-1] + (wl[-1] - wl[-2]) / 2]
        self._lnw = np.log(ds.tcwv.values)
        self.tcwv_range = (float(ds.tcwv[0]), float(ds.tcwv[-1]))

        # REPTRAN bands of the grid range (the points are sorted by band)
        point_band_wl = ds.band_wl.values
        keep = (point_band_wl >= edges[0] - 1.) & (point_band_wl < edges[-1] + 1.)   # bands overlapping the grid
        point_band_wl = point_band_wl[keep]
        self.k = ds.k.values[:, keep].astype(float)                        # (tcwv, point)
        new_band = np.r_[True, point_band_wl[1:] != point_band_wl[:-1]] if keep.any() else np.zeros(0, bool)
        self.point_starts = np.flatnonzero(new_band)                       # first point of each band
        band_wl = point_band_wl[self.point_starts]
        point_band = np.cumsum(new_band) - 1
        weight = ds.weight.values[keep]
        self.weight = weight / np.bincount(point_band, weights=weight)[point_band]   # sum 1 in each band

        # cells: mean of the bands centred in the cell, else the nearest band (between the first and last bands)
        self.nwl = len(wl)
        self.block = block
        band_cell = np.digitize(band_wl, edges) - 1
        inside = (band_cell >= 0) & (band_cell < self.nwl)
        self.mask = np.zeros(self.nwl, dtype=bool)
        if len(band_wl):
            # span of the table: centres of the end bands +- half their spacing
            lo = band_wl[0] - (band_wl[1] - band_wl[0]) / 2 if len(band_wl) > 1 else band_wl[0]
            hi = band_wl[-1] + (band_wl[-1] - band_wl[-2]) / 2 if len(band_wl) > 1 else band_wl[-1]
            self.mask[(wl >= lo) & (wl <= hi)] = True
            self.mask[band_cell[inside]] = True
        n_in_cell = np.bincount(band_cell[inside], minlength=self.nwl)
        rows, cols = band_cell[inside], np.flatnonzero(inside)
        vals = 1. / n_in_cell[rows]
        empty = np.flatnonzero(self.mask & (n_in_cell == 0))
        if len(empty):
            j = np.clip(np.searchsorted(band_wl, wl[empty]), 1, len(band_wl) - 1)
            nearest = np.where(wl[empty] - band_wl[j - 1] < band_wl[j] - wl[empty], j - 1, j)
            rows, cols, vals = np.r_[rows, empty], np.r_[cols, nearest], np.r_[vals, np.ones(len(empty))]
        self._cell_rows, self._cell_cols, self._cell_vals = rows, cols, vals
        self.cells = np.flatnonzero(self.mask)
        self._point_band = point_band
        # cell of each point (cell of its band centre), for the absorbers given per cell
        self._point_cell = np.clip(band_cell, 0, self.nwl - 1)[point_band]

    def band_transmittance_to_cells(self, t_band):
        '''
        Transmittance of the cells of the grid from that of the REPTRAN bands.

        :param t_band: array (N, bands)
        :return: array (N, len(wl)), 1 in the cells not covered
        '''
        out = np.zeros((t_band.shape[0], self.nwl))
        np.add.at(out.T, self._cell_rows, (t_band[:, self._cell_cols] * self._cell_vals).T)
        out[:, ~self.mask] = 1.
        return out

    def k_of(self, tcwv):
        '''
        Absorption per unit column (m2 kg-1) at the points of the grid for the columns `tcwv`.

        :param tcwv: 1-D array of N columns (kg m-2)
        :return: array (N, points)
        '''
        x = np.clip(np.log(np.maximum(tcwv, 1e-12)), self._lnw[0], self._lnw[-1])
        i = np.clip(np.searchsorted(self._lnw, x) - 1, 0, len(self._lnw) - 2)
        f = ((x - self._lnw[i]) / (self._lnw[i + 1] - self._lnw[i]))[:, None]
        return (1 - f) * self.k[i] + f * self.k[i + 1]

    def _reduce(self, t):
        '''Weighted mean over the points of each band, then over the bands of each cell.'''
        return self.band_transmittance_to_cells(np.add.reduceat(t * self.weight, self.point_starts, axis=1))

    def transmittance(self, tcwv, air_mass):
        r'''
        Cell-averaged direct transmittance :math:`\langle \exp(-m\, W\, k(W)) \rangle` (1 outside the table).

        :param tcwv: column :math:`W` (kg m-2), scalar or array
        :param air_mass: air mass :math:`m`, broadcast with `tcwv`
        :return: array of shape ``broadcast(tcwv, air_mass).shape + (len(wl),)``
        '''
        tcwv, air_mass = np.broadcast_arrays(np.asarray(tcwv, dtype=float), np.asarray(air_mass, dtype=float))
        shape = tcwv.shape
        tcwv, air_mass = tcwv.reshape(-1), air_mass.reshape(-1)
        out = np.ones((tcwv.size, self.nwl))
        for i in range(0, tcwv.size if len(self.cells) else 0, self.block):
            b = slice(i, i + self.block)
            x = (air_mass[b] * tcwv[b])[:, None] * self.k_of(tcwv[b])
            out[b] = self._reduce(np.exp(-x))
        return out.reshape(shape + (self.nwl,))

    def transmittance_path_length(self, tcwv, air_mass, eta, s2, tau_add=None):
        r'''
        Cell-averaged transmittance of the photon path-length model (:py:func:`~gasabs.path_length_transmittance`):
        :math:`\langle (1 + s^2 \eta\, (\tau_c + m\, W\, k(W)))^{-1/s^2} \rangle`, with :math:`\tau_c` the optical
        path of the other absorbers along the geometric path (constant in a cell); without the table
        (cells not covered), :math:`(1 + s^2 \eta\, \tau_c)^{-1/s^2}`.

        :param tcwv: column :math:`W` (kg m-2), N values
        :param air_mass: geometric air mass :math:`m`, N values
        :param eta: ratio of the mean path to the geometric path, N values
        :param s2: relative variance of the path distribution, N values
        :param tau_add: optical path of the other absorbers along the geometric path, array (N, len(wl)), or None
        :return: array (N, len(wl))
        '''
        tcwv, air_mass, eta, s2 = (np.asarray(v, dtype=float) for v in (tcwv, air_mass, eta, s2))
        n = np.broadcast(tcwv, air_mass, eta, s2).size
        tcwv, air_mass, eta, s2 = (np.broadcast_to(v, (n,)) if v.size == 1 else v.reshape(-1)
                                   for v in (tcwv, air_mass, eta, s2))
        tau_add = (np.zeros((n, self.nwl)) if tau_add is None
                   else np.asarray(tau_add, dtype=float).reshape(n, self.nwl))
        out = path_length_transmittance(eta[:, None] * tau_add, s2[:, None])
        if len(self.cells):
            for i in range(0, n, self.block):
                b = slice(i, i + self.block)
                x = (air_mass[b] * tcwv[b])[:, None] * self.k_of(tcwv[b]) + tau_add[b][:, self._point_cell]
                out[b, self.mask] = self._reduce(path_length_transmittance(eta[b, None] * x, s2[b, None]))[:, self.mask]
        return out
