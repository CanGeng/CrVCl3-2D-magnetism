#!/usr/bin/env python3
"""Extract scalar J and single-ion D from selection.json and OSZICAR files.

Convention:
  H = -sum J_ij e_i.e_j - sum D_i (e_i^z)^2
  J > 0 is ferromagnetic. D > 0 is z easy-axis.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path


MEV_TO_J = 1.602176634e-22


def system_path(arg: str, here: Path) -> Path:
    path = Path(arg)
    if path.exists():
        return path.resolve()
    candidate = here / arg
    if candidate.exists():
        return candidate.resolve()
    raise SystemExit(f"System directory not found: {arg}")


def energy_e0(run: Path, rel_path: str):
    oszicar = run / rel_path / "OSZICAR"
    if not oszicar.exists():
        return None
    matches = []
    for line in oszicar.read_text(errors="ignore").splitlines():
        match = re.search(r"E0=\s*([-+.0-9Ee]+)", line)
        if match:
            matches.append(float(match.group(1)))
    return matches[-1] if matches else None


def collect(run: Path, states, keys):
    energies = {}
    for key in keys:
        rel_path = states.get(key)
        if rel_path is None:
            return None
        energy = energy_e0(run, rel_path)
        if energy is None:
            return None
        energies[key] = energy
    return energies


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("system", nargs="?", default="CrI3", help="System dir or path. Defaults to CrI3")
    args = parser.parse_args()

    run = system_path(args.system, here)
    selection_path = run / "selection.json"
    if not selection_path.exists():
        raise SystemExit(f"selection.json not found: {selection_path}")

    selection = json.loads(selection_path.read_text())
    print(f"# {run}")
    print("# Convention: H=-J e_i.e_j - D (e_z)^2; J>0 FM; D>0 z easy-axis")

    print("\n[J]")
    print(f"{'group':10s} {'species':8s} {'atoms':12s} {'axis':>4s} {'J_meV':>12s} {'J_J':>14s}")
    for group, info in selection.get("J", {}).items():
        states = info["states"]
        if {"uu", "ud", "du", "dd"} <= set(states):
            energies = collect(run, states, ["uu", "ud", "du", "dd"])
            j_ev = None if energies is None else (energies["ud"] + energies["du"] - energies["uu"] - energies["dd"]) / 4
            if energies is not None:
                print(f"# {group} DMI check E_ud-E_du = {(energies['ud'] - energies['du']) * 1000:+.6f} meV")
        elif {"uu", "ud", "dd"} <= set(states):
            energies = collect(run, states, ["uu", "ud", "dd"])
            j_ev = None if energies is None else (2 * energies["ud"] - energies["uu"] - energies["dd"]) / 4
        else:
            j_ev = None
        atoms = tuple(info["atoms"])
        if j_ev is None:
            print(f"{group:10s} {info['species']:8s} {str(atoms):12s} {info.get('axis','?'):>4s} {'missing':>12s} {'missing':>14s}")
        else:
            j_mev = j_ev * 1000
            print(f"{group:10s} {info['species']:8s} {str(atoms):12s} {info.get('axis','?'):>4s} {j_mev:12.6f} {j_mev * MEV_TO_J:14.6e}")

    print("\n[D]")
    print(f"{'group':10s} {'species':8s} {'atoms':12s} {'D_meV':>12s} {'D_J':>14s} {'type':>10s}")
    for group, info in selection.get("D", {}).items():
        energies = collect(run, info["states"], ["x", "z"])
        atoms = tuple(info["atoms"])
        if energies is None:
            print(f"{group:10s} {info['species']:8s} {str(atoms):12s} {'missing':>12s} {'missing':>14s} {'missing':>10s}")
            continue
        d_mev = (energies["x"] - energies["z"]) * 1000
        kind = "easy-axis" if d_mev > 0 else "easy-plane"
        print(f"{group:10s} {info['species']:8s} {str(atoms):12s} {d_mev:12.6f} {d_mev * MEV_TO_J:14.6e} {kind:>10s}")


if __name__ == "__main__":
    main()
