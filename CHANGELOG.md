# Changelog

## 0.1.0 (2026-12-08)

- Extraction from `radcalnet_oc.kernel` (develop 5e5d1da): `Gases`, `O2LineByLine`, `GaseousTransmittance`,
  `GasCoupling`, `path_length_transmittance`, `path_length_transmittance_mixture`, and the gas tables
  (REPTRAN, line-by-line O2, coupling tables eta and ppld, PRISMA water-vapour transmittance).
- `GaseousTransmittance.DEFAULT_O2_MODEL` (`'lbl'`) replaces the radcalnet_oc configuration setting.
- `gasabs.files`: table paths, `open_gas_lut`, registry with checksums and provenance (`registry`, `verify`).
- Reference transmittances from radcalnet_oc 5e5d1da, reproduced in the tests.
- `scripts/make_o2_lbl_lut.py` moved from radcalnet_oc (writes to `gasabs/data`).
