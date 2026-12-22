"""Withhold 1OMW waters and measure agreement in the original coordinate frame."""

import argparse
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.mmcifio import MMCIFIO
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist


def load_reference(path):
    """Check the single, fully occupied conformer used for this demonstration."""
    cif = MMCIF2Dict(str(path))
    cols = {k[11:]: v for k, v in cif.items() if k.startswith("_atom_site.")}
    if cif["_entry.id"] != ["1OMW"]:
        raise ValueError("Expected the original PDB 1OMW mmCIF file.")
    if (
        set(cols["pdbx_PDB_model_num"]) != {"1"}
        or set(cols["label_alt_id"]) - {".", "?"}
        or any(float(x) != 1.0 for x in cols["occupancy"])
    ):
        raise ValueError("This example requires one full-occupancy model without altlocs.")
    water = np.array(cols["auth_comp_id"]) == "HOH"
    if water.sum() != 26 or set(np.array(cols["type_symbol"])[water]) != {"O"}:
        raise ValueError("Expected the 26 deposited 1OMW water oxygens.")
    return cols, water


def strip(cols, water, path):
    """Write only the entry ID and the dry atom table, keeping original coordinates."""
    data = {"data_": "1OMW", "_entry.id": ["1OMW"]}
    for name, values in cols.items():
        data["_atom_site." + name] = [v for v, wet in zip(values, water, strict=True) if not wet]
    writer = MMCIFIO()
    writer.set_dict(data)
    with path.open("x", encoding="utf-8") as handle:
        writer.save(handle)
    print(f"Withheld {water.sum()} waters. Wrote {(~water).sum()} atoms to {path}.")


def match(distances):
    """Maximize one-to-one matches at 1 Å, then minimize their total distance."""
    # A single out-of-range edge costs more than all feasible distances combined.
    allowed = distances <= 1.0 + 1e-9
    cost = np.where(allowed, distances, min(distances.shape) + 1.0)
    rows, cols = linear_sum_assignment(cost)
    return {i: j for i, j in zip(rows, cols, strict=True) if allowed[i, j]}


def compare(cols, water, sites):
    records = [r for r in sites.read_text().splitlines() if r.startswith(("ATOM  ", "HETATM"))]
    if not records or any(r[12:16].strip() not in {"O", "OW", "OH2"} for r in records):
        raise ValueError("Expected a nonempty sites.pdb with predicted water oxygens only.")
    pred = np.array([[r[i : i + 8] for i in (30, 38, 46)] for r in records], dtype=float)
    obs = np.array([cols["Cartn_" + axis] for axis in "xyz"], dtype=float).T[water]
    dist = cdist(pred, obs)
    if not np.isfinite(dist).all():
        raise ValueError("Invalid coordinates.")
    pairs = match(dist)
    labels = [cols["auth_asym_id"][j] + cols["auth_seq_id"][j] for j in np.flatnonzero(water)]
    print(f"{len(pairs)}/{len(pred)} predictions matched distinct 1OMW waters within 1.0 Å.")
    for i, r in enumerate(records):
        site = r[21:27].strip()
        if i in pairs:
            j = pairs[i]
            print(f"{site}  {labels[j]}  {dist[i, j]:.3f} Å")
        else:
            print(f"{site}  unmatched")
    if not pairs:
        raise ValueError("No matched sites. Check the coordinate frame and input structures.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path, help="Original 1OMW.cif")
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--strip", type=Path, metavar="DRY.cif", help="Write a dry target")
    action.add_argument("--sites", type=Path, metavar="sites.pdb", help="Compare oxygen sites")
    args = parser.parse_args()
    try:
        cols, water = load_reference(args.reference)
        if args.strip:
            strip(cols, water, args.strip)
        else:
            compare(cols, water, args.sites)
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
