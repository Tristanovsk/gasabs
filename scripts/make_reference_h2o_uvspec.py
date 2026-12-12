"""
Reference water-vapour transmittances of libRadtran uvspec for the tests of H2OReptran
(tests/reference/h2o_reptran_uvspec.csv).

uvspec 2.0 (``mol_abs_param reptran fine``, AFGL US standard with the H2O profile scaled to the column, direct
irradiance at the surface without Rayleigh scattering): transmittance ``edir(W) / edir(W = 1e-4)`` at the
output wavelengths of REPTRAN (band means), averaged over Gaussian bands. Columns 5, 20, 50 kg m-2, air
mass 2.3 (sun only, plane parallel).

Usage (uvspec on the PATH)::

    python scripts/make_reference_h2o_uvspec.py [--data /usr/local/share/libRadtran/data]
"""
import argparse
import io
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[1] / 'tests' / 'reference' / 'h2o_reptran_uvspec.csv'
BANDS = {'g709': (709., 15.), 'g842': (842., 100.), 'g945': (945., 20.), 'g1375': (1375., 30.)}  # centre, FWHM (nm)
TCWV = (5., 20., 50.)
AIR_MASS = 2.3


def gaussian(wl, centre, fwhm):
    return np.exp(-4 * np.log(2) * ((wl - centre) / fwhm) ** 2)


def uvspec(data, tcwv, air_mass, lo, hi):
    inp = (f'data_files_path {data}\natmosphere_file {data}/atmmod/afglus.dat\nsource solar\n'
           f'mol_abs_param reptran fine\nwavelength {lo} {hi}\nmol_modify H2O {max(tcwv, 1e-4)} MM\n'
           f'sza {np.degrees(np.arccos(1 / air_mass))}\nrte_solver disort\nno_scattering mol\nzout 0\n'
           f'output_user lambda edir\nquiet\n')
    run = subprocess.run(['uvspec'], input=inp, capture_output=True, text=True, check=True)
    return np.loadtxt(io.StringIO(run.stdout)).reshape(-1, 2)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    parser.add_argument('--data', default='/usr/local/share/libRadtran/data', help='libRadtran data folder')
    parser.add_argument('--output', default=str(OUT))
    args = parser.parse_args()
    rows = []
    for band, (c, fwhm) in BANDS.items():
        lo, hi = c - 1.5 * fwhm, c + 1.5 * fwhm
        ref = uvspec(args.data, 0., AIR_MASS, lo, hi)
        g = gaussian(ref[:, 0], c, fwhm)
        for w in TCWV:
            t = uvspec(args.data, w, AIR_MASS, lo, hi)[:, 1] / ref[:, 1]
            rows.append({'band': band, 'centre': c, 'fwhm': fwhm, 'tcwv': w, 'air_mass': AIR_MASS,
                         'transmittance': np.trapezoid(g * t, ref[:, 0]) / np.trapezoid(g, ref[:, 0])})
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(args.output, index=False, float_format='%.6f')
    print('written', args.output)


if __name__ == '__main__':
    main()
