#!/usr/bin/env python3
"""Select a minimal scalar J/D subset from a sym4state/<system> run.

The script reads cal/group_*/conf_*/INCAR, decodes M_CONSTR, writes:
  selection.json
  cal_dir_list.minimal

Use --activate to replace cal_dir_list with the minimal list while backing up the
full generated list as cal_dir_list.full.
"""

from __future__ import annotations

import argparse
import json
import re
from collections import Counter
from pathlib import Path


MAGNETIC = {"Cr", "V"}


def system_path(arg: str, here: Path) -> Path:
    path = Path(arg)
    if path.exists():
        return path.resolve()
    candidate = here / arg
    if candidate.exists():
        return candidate.resolve()
    raise SystemExit(f"System directory not found: {arg}")


def read_magnetic_species(run: Path):
    poscars = sorted((run / "cal").glob("group_*/conf_*/POSCAR"))
    if not poscars:
        raise SystemExit(f"No generated POSCAR files under {run / 'cal'}")
    lines = poscars[0].read_text().splitlines()
    elements = lines[5].split()
    counts = [int(x) for x in lines[6].split()]
    idx_to_species = {}
    atom_index = 0
    for element, count in zip(elements, counts):
        for _ in range(count):
            atom_index += 1
            if element in MAGNETIC:
                idx_to_species[atom_index] = element
    n_magnetic = max(idx_to_species) if idx_to_species else 0
    if n_magnetic == 0:
        raise SystemExit(f"No magnetic atoms found in {poscars[0]}")
    return idx_to_species, n_magnetic


def read_mconstr(conf_dir: Path, n_magnetic: int):
    text = (conf_dir / "INCAR").read_text(errors="ignore")
    match = re.search(r"(?im)^\s*M_CONSTR\s*=\s*([^\n]+)", text)
    if not match:
        return None
    values = [float(x) for x in match.group(1).split()]
    return [tuple(values[3 * i : 3 * i + 3]) for i in range(n_magnetic)]


def direction(vector):
    axes = "xyz"
    for index, component in enumerate(vector):
        if abs(component) > 0.5:
            return ("+" if component > 0 else "-") + axes[index]
    return "0"


def nonzero(vector):
    return any(abs(component) > 0.5 for component in vector)


def decode_group(conf_dirs, n_magnetic: int):
    pair_counts = Counter()
    per_conf = {}
    for conf_dir in conf_dirs:
        spins = read_mconstr(conf_dir, n_magnetic)
        if spins is None:
            continue
        nonzero_spins = [spin for spin in spins if nonzero(spin)]
        if not nonzero_spins:
            per_conf[conf_dir.name] = (conf_dir, spins)
            continue
        background = Counter(nonzero_spins).most_common(1)[0][0]
        active = tuple(i + 1 for i, spin in enumerate(spins) if nonzero(spin) and spin != background)
        if active:
            pair_counts[active] += 1
        per_conf[conf_dir.name] = (conf_dir, spins)
    if not pair_counts:
        return None, per_conf
    return pair_counts.most_common(1)[0][0], per_conf


def find_pair_states(atoms, per_conf):
    i, j = atoms
    for axis in ("z", "x", "y"):
        plus = "+" + axis
        minus = "-" + axis
        states = {}
        for _, (conf_dir, spins) in per_conf.items():
            key = (direction(spins[i - 1]), direction(spins[j - 1]))
            if key == (plus, plus):
                states["uu"] = conf_dir
            elif key == (plus, minus):
                states["ud"] = conf_dir
            elif key == (minus, plus):
                states["du"] = conf_dir
            elif key == (minus, minus):
                states["dd"] = conf_dir
        if {"uu", "ud", "dd"} <= set(states):
            return axis, states
    return None, {}


def find_single_states(atoms, per_conf):
    i = atoms[0]
    states = {}
    for _, (conf_dir, spins) in per_conf.items():
        spin_dir = direction(spins[i - 1])
        if spin_dir in ("+x", "-x") and "x" not in states:
            states["x"] = conf_dir
        elif spin_dir == "+z":
            states["z"] = conf_dir
    return states


def set_incar_line(conf_dir: Path, key: str, value: str):
    incar = conf_dir / "INCAR"
    lines = incar.read_text(errors="ignore").splitlines()
    updated = False
    out = []
    pattern = re.compile(rf"(?i)^\s*{re.escape(key)}\s*=")
    for line in lines:
        if pattern.match(line):
            out.append(f"{key} = {value}")
            updated = True
        else:
            out.append(line)
    if not updated:
        out.append(f"{key} = {value}")
    incar.write_text("\n".join(out) + "\n")


def prep(run: Path, activate: bool):
    idx_to_species, n_magnetic = read_magnetic_species(run)
    selected = []
    selection = {"run": str(run), "J": {}, "D": {}}

    groups = sorted((run / "cal").glob("group_*"), key=lambda p: int(p.name.split("_")[-1]))
    for group in groups:
        conf_dirs = sorted(group.glob("conf_*"), key=lambda p: int(p.name.split("_")[-1]))
        atoms, per_conf = decode_group(conf_dirs, n_magnetic)
        if not atoms:
            print(f"{group.name}: no active atoms decoded")
            continue
        species = lambda atom: idx_to_species.get(atom, "?")
        if len(atoms) == 1:
            states = find_single_states(atoms, per_conf)
            if {"x", "z"} <= set(states):
                selected.extend([states["x"], states["z"]])
                selection["D"][group.name] = {
                    "species": species(atoms[0]),
                    "atoms": list(atoms),
                    "states": {key: str(path.relative_to(run)) for key, path in states.items() if key in {"x", "z"}},
                }
                print(f"{group.name}: D {species(atoms[0])} atom={atoms}")
            else:
                print(f"{group.name}: missing x/z single-ion states for atom={atoms}")
        elif len(atoms) == 2:
            axis, states = find_pair_states(atoms, per_conf)
            if states:
                for key in ("uu", "ud", "du", "dd"):
                    if key in states:
                        selected.append(states[key])
                pair_species = "-".join(sorted({species(atoms[0]), species(atoms[1])}))
                selection["J"][group.name] = {
                    "species": pair_species,
                    "atoms": list(atoms),
                    "axis": axis,
                    "states": {key: str(path.relative_to(run)) for key, path in states.items() if key in {"uu", "ud", "du", "dd"}},
                }
                print(f"{group.name}: J {pair_species} atoms={atoms} axis={axis} states={sorted(states)}")
            else:
                print(f"{group.name}: no complete pair states for atoms={atoms}")
        else:
            print(f"{group.name}: active atoms={atoms}; keep full group or use Sym4state.post_process")

    selected = sorted(set(selected), key=lambda p: (p.parts[-2], int(p.name.split("_")[-1])))
    if not selected:
        print("No minimal subset selected; leaving cal_dir_list unchanged")
        return

    for conf_dir in selected:
        set_incar_line(conf_dir, "ISYM", "-1")

    list_path = run / "cal_dir_list.minimal"
    list_path.write_text("".join(f"./{path.relative_to(run)}/\n" for path in selected))
    (run / "selection.json").write_text(json.dumps(selection, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {list_path} with {len(selected)} entries")
    print(f"wrote {run / 'selection.json'}")

    if activate:
        current = run / "cal_dir_list"
        full = run / "cal_dir_list.full"
        if current.exists() and not full.exists():
            current.rename(full)
            print(f"backed up full list to {full}")
        current.write_text(list_path.read_text())
        print(f"activated minimal list at {current}")


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("systems", nargs="*", default=["CrI3"], help="System dirs or paths. Defaults to CrI3")
    parser.add_argument("--activate", action="store_true", help="Replace cal_dir_list with cal_dir_list.minimal")
    args = parser.parse_args()
    for system in args.systems:
        run = system_path(system, here)
        print(f"\n## {run}")
        prep(run, args.activate)


if __name__ == "__main__":
    main()
