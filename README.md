# gasabs

Gaseous absorption of the atmosphere and its coupling with the scattering, shared by the radiative transfer of
the processors of the family (radcalnet_oc, hGRS, GRS, S3FLEX, invRrs): one implementation and one set of tables
instead of the ported copies (roadmap 2027, section 5.3).

- `GaseousTransmittance`: direct transmittance from the REPTRAN fine table, line-by-line O2 in the O2-B and O2-A
  bands (`o2_model='lbl'`, default) or REPTRAN (`'reptran'`); photon path-length transmittance and coupled
  transmittance of each term of the signal (`atm` path reflectance, `w` water-leaving term, `Ed` irradiance);
- `TermTransmittance`: the same physics from the vertical optical thicknesses, per term of the TOA signal
  (`dir`, `atm`, `w`), numpy arrays for the processors (interface of hGRS, `o2_model` `lbl_o2b` / `lbl` /
  `reptran`);
- `H2OReptran`: water-vapour transmittance averaged over the REPTRAN representative wavelengths with their
  weights, as libRadtran does, instead of `exp(-m tau)` of the mean optical thickness of each band (which absorbs
  too much in the saturated bands: Sentinel-2 B9 +5 % of the absorbed fraction, B8 +17 %); self broadening
  (absorption per unit column function of the column);
- `GasCoupling`: coupling tables fitted on SOS-ABS coupled simulations (forms `eta`, `blend`, `ppld`, `ppld2`);
- `NO2Coupling`, `split_no2_column`: effective NO2 column per term of the TOA signal (stratospheric part along the direct
  beam, tropospheric part with a factor per term);
- `path_length_transmittance`, `path_length_transmittance_mixture`;
- tables with their checksums and provenance: `gasabs.registry()`, `gasabs.verify()`.

```python
import gasabs
gt = gasabs.GaseousTransmittance(gasabs.open_gas_lut())
gt.pressure, gt.air_mass = 1013., 2.5
gt.gas_tc['h2o'] = 25.                     # kg m-2
Tg = gt.get_gaseous_transmittance()        # direct beam
cp = gasabs.GasCoupling(gasabs.GAS_COUPLING_PPLD_FILE)
T_atm = gt.get_coupled_transmittance(2.5, 'atm', aot550=0.1, coupling=cp)
```

## Versions

0.5.0 (in development) changes the default photon path-length tables: window H2O-700 (698-712 nm, OLCI Oa11, Sentinel-2 B5) added,
other windows unchanged. The former transmittances are obtained with the former tables:

```python
cp = gasabs.GasCoupling(gasabs.GAS_COUPLING_PPLD_V2_FILE)      # full range: GAS_COUPLING_PPLD_FULLRANGE_V3_FILE
```

It also adds `NO2Coupling` and its table `gas_coupling_no2.csv`, which the processors use explicitly.

0.4.0 adds the setting `h2o_model` of `GaseousTransmittance` and `TermTransmittance`: `'mean_tau'` (default,
transmittances of 0.3 bit for bit) or `'representative'` (`H2OReptran`, outside the cells of the line-by-line O2;
the coupling tables, fitted with the mean optical thickness, are used as they are).

```python
gt = gasabs.GaseousTransmittance(gasabs.open_gas_lut(), h2o_model='representative')
```

0.3.0 adds `H2OReptran` and its table `h2o_reptran_fine.nc`; the former classes and tables are unchanged (reference
values of radcalnet_oc and hGRS reproduced), the processors switch to it by a setting of their own.

0.2.0 adds the interface of hGRS (`TermTransmittance`); its reference values of hGRS 2.1.0
(`tests/reference/reference_hgrs_2c6ac23.nc`) are reproduced bit for bit.

### 0.1.0: extraction

The code and tables of `radcalnet_oc.kernel` (develop 5e5d1da, after v1.2.0) moved without change, apart from the
module paths and the default `o2_model` (class attribute `GaseousTransmittance.DEFAULT_O2_MODEL` instead of the
radcalnet_oc configuration). `tests/reference/` holds transmittances computed with radcalnet_oc at that commit
(`scripts/make_reference.py`); the CI reproduces them to 1e-12.

Physics changes (explicit term above the absorber in the saturated windows, `ppld2` tables, coupling beyond
990 nm, line-by-line H2O) are made only here, each as a setting whose former value reproduces the former
transmittances, in a minor version that the release sets pin.

## Tables

| file | content | origin |
|---|---|---|
| `lut_abs_opt_thickness_normalized.nc` | REPTRAN fine optical thickness, 9 gases, 350-2600 nm | radcalnet_oc 0e0a5cc |
| `o2_lbl_tau.nc` | O2 line by line (HITRAN), O2-B and O2-A | `scripts/make_o2_lbl_lut.py`, radcalnet_oc 6607695 |
| `gas_coupling_eta.csv` | coupling, forms eta / blend | SOS-ABS set v2, radcalnet_oc 3739376 |
| `gas_coupling_ppld.csv` | coupling, photon path-length model, default up to 0.4 | SOS-ABS set v2, radcalnet_oc 27bf045 |
| `gas_coupling_ppld_h2o700.csv` | the same, with the window 698-712 nm: **default** from 0.5 | SOS-ABS set v2 and 698-712 nm runs, December 2026 |
| `gas_coupling_ppld_fullrange.csv` | coupling, photon path-length model, 364-2500 nm | fitted for hGRS, hGRS df9755b |
| `gas_coupling_ppld_fullrange_h2o700.csv` | the same, with the window 698-712 nm: **default** full-range table from 0.5 | rows of the two tables above |
| `gas_coupling_no2.csv` | factor of the tropospheric NO2 column per term (`NO2Coupling`), 365-560 nm | SOS-ABS simulations, radcalnet_oc `make_luts_no2.py`, b1b1307 |
| `h2o_reptran_fine.nc` | H2O at the REPTRAN representative wavelengths, weights, 0.5-80 kg m-2 | `scripts/make_h2o_reptran_lut.py` (libRadtran 2.0 data) |
| `water_vapor_transmittance.nc` | H2O transmittance of the PRISMA bands | radcalnet_oc 0e0a5cc |

Checksums and details: `gasabs/data/registry.yml`.

## Releasing on PyPI

`.github/workflows/pypi.yml` (trusted publishing, no token): a pushed tag `v*` matching `gasabs.__version__` builds,
checks the wheel (tables of the registry present), runs the tests on the installed wheel and publishes on PyPI;
"Run workflow" in the Actions tab publishes on TestPyPI or PyPI by hand. Before the first run, declare the pending
publisher on pypi.org (and test.pypi.org): project `gasabs`, owner `Tristanovsk`, repository `gasabs`, workflow
`pypi.yml`, environment `pypi` (`testpypi`).

## License

Apache-2.0 (as radcalnet_oc, where the code comes from).
