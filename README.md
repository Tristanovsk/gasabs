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
- `GasCoupling`: coupling tables fitted on SOS-ABS coupled simulations (forms `eta`, `blend`, `ppld`, `ppld2`);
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
| `gas_coupling_ppld.csv` | coupling, photon path-length model | SOS-ABS set v2, radcalnet_oc 27bf045 |
| `gas_coupling_ppld_fullrange.csv` | coupling, photon path-length model, 364-2500 nm | fitted for hGRS, hGRS df9755b |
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
