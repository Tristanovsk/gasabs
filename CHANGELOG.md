# Changelog

## Unreleased (0.5.0.dev1)

- **Change of the default photon path-length table**: `GAS_COUPLING_PPLD_FILE` is `gas_coupling_ppld_h2o700.csv`, the former
  table with the window H2O-700 (698-712 nm). This range had no coupling (direct transmittance) although OLCI Oa11 and
  Sentinel-2 B5 cover it. Same SOS-ABS simulations and fit as the other windows, whose rows are unchanged: only the
  coupled transmittances at 698-712 nm change (`GasCoupling` with this file, `TermTransmittance` by default). Simulated TOA
  reflectance over water: about +1 % in Oa11, +1.4 to +1.9 % in B5.
- `GAS_COUPLING_PPLD_FULLRANGE_FILE` is `gas_coupling_ppld_fullrange_h2o700.csv`: the same window in the full-range table.
- The former tables are unchanged and give the former values: `GAS_COUPLING_PPLD_V2_FILE` (`gas_coupling_ppld.csv`),
  `GAS_COUPLING_PPLD_FULLRANGE_V3_FILE` (`gas_coupling_ppld_fullrange.csv`); the reference tests use them.
- Validation: window mean of the path transmittance against the simulations, bias -20.2e-3 (direct) -> 1.5e-3; coastal
  matchups (VEIT, GABU, CORO, 2142 OLCI and MSI scenes): the step of the excess from 665 to 709 nm is halved, and the
  excess of Oa11 and B5 above the line of the neighbouring bands goes from 0.24-0.59e-3 to within 0.11e-3.
- Uncertainty: the table is fitted for an aerosol scale height of 2 km; with 1 km the coupling effect is 14-18 % smaller at
  an AOT of 0.15, 5 % at 0.05. The matchups in humid air suggest a correction about 30 % too strong (0.25e-3).
- `NO2Coupling`, `split_no2_column` (`gasabs.no2`): effective NO2 column per term of the TOA signal,
  `C_strat + eta_X C_trop`, the stratospheric part (`NO2_STRAT`, 3e15 molec cm-2) along the direct beam and the
  tropospheric excess of the total column (CAMS `tcno2`) with a factor per term: `'atm'` (path reflectance),
  `'w'` (water-leaving signal), `'Ed'` (irradiance), `'dir'` (1). The processors divided the whole signal by the
  direct transmittance of the total column: for 1e16 molec cm-2 in the boundary layer, rho_w too high by 1.8e-3
  (maritime) to 2.5e-3 (urban) at 412 nm, SZA 40 (SOS-ABS emulation of GRS).
- Table `gas_coupling_no2.csv` (registry, `GAS_COUPLING_NO2_FILE`): eta of R0, A and Ed fitted on SOS-ABS coupled
  simulations (radcalnet_oc make_luts_no2.py, commit b1b1307), layers 0-1 km (`'bl'`) and 2-5 km (`'ft'`), WMO
  maritime and urban aerosols, 365-560 nm, SZA 20-70, AOT550 0.05-0.4. At 412 nm, SZA 40, AOT 0.15: eta_atm 0.29
  (bl, maritime), 0.25 (bl, urban), 0.63 (ft); eta_w, eta_Ed 1.2.
- `NO2Coupling` changes none of the other transmittances; tests `tests/test_no2.py`.

## 0.4.1 (2026-12-13)

- Docstrings only: the references added in 0.4.0 (`gasabs.H2OReptran`, `DEFAULT_H2O_MODEL`, `h2o_rep`,
  `h2o_rep_mask`) are written as literals. The subclass of radcalnet_oc (`ConfiguredGaseousTransmittance`)
  inherits these docstrings, and its strict documentation build could not resolve them. No change of the code or
  of the transmittances.

## 0.4.0 (2026-12-13)

- Setting `h2o_model` of `GaseousTransmittance` (and class attribute `DEFAULT_H2O_MODEL`) and of
  `TermTransmittance`: `'mean_tau'` (default; `exp(-m tau)` of the mean optical thickness of each REPTRAN band,
  transmittances of 0.3 reproduced bit for bit, reference values of radcalnet_oc and hGRS unchanged) or
  `'representative'` (`H2OReptran`: average over the REPTRAN representative wavelengths, self broadening). With
  `'representative'`, the direct transmittance (`Tgas('h2o')`, `get_gaseous_transmittance`, `TermTransmittance.total`
  and `water_vapor`), the photon path-length transmittance (`get_path_length_transmittance`, forms `ppld` and
  `ppld2`, the optical path of the other gases added in each cell) and the coupled transmittance
  (`get_coupled_transmittance`, all forms) use it. Sentinel-2 B9-like band (930-960 nm, 25 kg m-2, air mass 2.5):
  mean transmittance 0.142 -> 0.183.
- The cells of the line-by-line O2 bands keep the mean optical thickness of H2O (`h2o_rep_mask`), so that the
  sub-cell distributions of O2 and H2O are not combined; the water vapour absorbs little there.
- The coupling tables were fitted with the mean optical thickness: with `'representative'` they are used as they
  are, not refitted; the processors switch by a setting of their own after their own validation.
- `H2O_MODELS`, `H2O_MODEL` exported; tests `tests/test_h2o_model.py`.

## 0.3.0 (2026-12-12)

- `H2OReptran` (`gasabs.h2o`): water-vapour transmittance averaged over the REPTRAN fine representative wavelengths
  of each band with their weights (1 to 18 per band), then over the bands of each cell of a wavelength grid
  (nearest band for grids finer than the bands); direct (`transmittance(tcwv, air_mass)`) and photon path-length
  (`transmittance_path_length`) forms. The table `lut_abs_opt_thickness_normalized.nc` keeps one H2O optical
  thickness per band, and `exp(-m tau)` of that mean absorbs too much where the lines saturate: against uvspec
  (reptran fine, US standard scaled, air mass 2.3, 5-50 kg m-2) the absorbed fraction of Sentinel-2 B9 was
  +1 to +13 % (now within 0.1 %), B8 +14 to +19 % (0.1 %), B5 +4 to +13 % (1 %); the column that gives the B9
  transmittance was 0.7-0.9 times the true one.
- Table `h2o_reptran_fine.nc` (registry, `H2O_REPTRAN_FILE`): absorption per unit column at the 35 900 points of
  the 21 685 REPTRAN fine bands 349.9-2600 nm, for 13 columns 0.5-80 kg m-2 (self broadening: B9 transmittance
  -3 to -8 % between 5 and 50 kg m-2 at a fixed absorption per unit column), from the REPTRAN H2O lookup over the
  AFGL US standard profile (`scripts/make_h2o_reptran_lut.py`).
- uvspec reference values `tests/reference/h2o_reptran_uvspec.csv` (`scripts/make_reference_h2o_uvspec.py`) and
  tests.
- Former classes and tables unchanged: radcalnet_oc and hGRS reference values reproduced.

## 0.2.0 (2026-12-08)

- `TermTransmittance` (`gasabs.terms`): the interface of hGRS (`hgrs.gas_coupling.GasTransmittance`), from the
  vertical optical thicknesses, per term of the TOA signal (`dir`, `atm`, `w`), with the O2 models `lbl_o2b`,
  `lbl`, `reptran` and the couplings `path_length`, `decoupled`; built on `GasCoupling` and `O2LineByLine`
  instead of the hGRS copies. hGRS 2.1.0 reproduced bit for bit (`tests/reference/reference_hgrs_2c6ac23.nc`,
  `scripts/make_reference_hgrs.py`).
- Table `gas_coupling_ppld_fullrange.csv` (photon path-length model, 19 windows 364-2500 nm, fitted for hGRS,
  from hGRS df9755b), `GAS_COUPLING_PPLD_FULLRANGE_FILE`, `table_file(name)`.
- `O2LineByLine(wl_max=...)`: lines kept below a wavelength (O2-B band only with 730 nm).
- `GasCoupling`: rows cached (per-pixel calls), `has(term, window)`.
- radcalnet_oc 5e5d1da reference values unchanged.

## 0.1.0 (2026-12-08)

- Extraction from `radcalnet_oc.kernel` (develop 5e5d1da): `Gases`, `O2LineByLine`, `GaseousTransmittance`,
  `GasCoupling`, `path_length_transmittance`, `path_length_transmittance_mixture`, and the gas tables
  (REPTRAN, line-by-line O2, coupling tables eta and ppld, PRISMA water-vapour transmittance).
- `GaseousTransmittance.DEFAULT_O2_MODEL` (`'lbl'`) replaces the radcalnet_oc configuration setting.
- `gasabs.files`: table paths, `open_gas_lut`, registry with checksums and provenance (`registry`, `verify`).
- Reference transmittances from radcalnet_oc 5e5d1da, reproduced in the tests.
- `scripts/make_o2_lbl_lut.py` moved from radcalnet_oc (writes to `gasabs/data`).
