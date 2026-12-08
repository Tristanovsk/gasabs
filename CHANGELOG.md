# Changelog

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
