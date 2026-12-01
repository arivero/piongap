"""Finite-volume check of the order-t² meson dispersion and the boundary baryon shift."""

import argparse
import json

import numpy as np

from gauss_chain import build_sector
from large_probes import low_modes


def run(sites):
    meson = build_sector(sites, sites//2)
    baryon = build_sector(sites, sites//2+1)
    mass, electric = 2., 1.
    energy = 2*mass + 4*electric/3
    j = np.arange(sites-1)
    predicted = (6+2-2*np.cos(np.pi*j/(sites-1)))/energy-2/mass
    rows = []
    for hopping in (.03125, .0625, .125, .25, .375):
        ev, _ = low_modes(meson.hamiltonian(mass, electric, hopping), sites)
        eb, _ = low_modes(baryon.hamiltonian(mass, electric, hopping), sites//2)
        meson_coeff = (ev[1:sites] - ev[0] - energy)/hopping**2
        charge_coeff = (eb[:sites//2] - ev[0] - 3*mass)/hopping**2
        expected = np.full(sites//2, 6/energy)
        expected[0] = 3/energy
        rows.append({"hopping": hopping, "meson_coefficient_max_error": float(abs(meson_coeff-predicted).max()),
                     "baryon_coefficient_max_error": float(abs(charge_coeff-expected).max()),
                     "edge_baryon_coefficient": float(charge_coeff[0]),
                     "lightest_meson_coefficient": float(meson_coeff[0])})
    return {"sites": sites, "rows": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sites", type=int, nargs="+", default=[2, 4, 6, 8])
    print(json.dumps([run(s) for s in parser.parse_args().sites], indent=2))
