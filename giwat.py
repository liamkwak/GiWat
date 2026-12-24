#!/usr/bin/env python3
"""GiWat maps recurrent internal hydration sites in heterotrimeric G proteins."""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import platform
import re
import tempfile
import urllib.request
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import Bio
import numpy as np
import scipy
from Bio.Align import PairwiseAligner
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from numpy.linalg import norm
from scipy import ndimage
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

VERSION = "0.1.0"
DEFAULT_CATALOG = """pdb,role,alpha,beta,gamma
6CRK,template,A,B,G
1GP2,template,A,B,G
1OMW,check,,B,G
1TBG,check,,A,
1TBG,check,,B,
1TBG,check,,C,
1TBG,check,,D,
"""
ROLES = ("alpha", "beta", "gamma")
WATERS = {"HOH", "DOD", "WAT", "H2O", "TIP", "TIP3", "SOL"}
AA = {
    **protein_letters_3to1,
    "HSD": "H",
    "HSE": "H",
    "HSP": "H",
    "HIE": "H",
    "HID": "H",
    "HIP": "H",
    "CYSP": "C",
    "CYSG": "C",
    "CYX": "C",
    "GLYM": "G",
    "MSE": "M",
    "ASH": "D",
    "GLH": "E",
    "LYN": "K",
}
MISSING = {"", "?", "."}


@dataclass(frozen=True)
class Atom:
    chain: str
    resi: str
    resname: str
    name: str
    element: str
    occ: float
    bfactor: float | None

    @property
    def key(self):
        return self.chain, self.resi

    @property
    def label(self):
        return f"{self.chain}:{self.resi}:{self.resname}:{self.name}"

    @property
    def water(self):
        return self.resname in WATERS

    @property
    def protein(self):
        return self.resname in AA


@dataclass
class Model:
    code: str
    atoms: list[Atom]
    xyz: np.ndarray
    digest: str

    def dry(self):
        keep = [i for i, a in enumerate(self.atoms) if not a.water]
        return Model(self.code, [self.atoms[i] for i in keep], self.xyz[keep], self.digest)


def cif_records(data):
    """Use author identifiers and retain insertion codes."""
    fields = [
        "auth_asym_id",
        "auth_seq_id",
        "auth_comp_id",
        "auth_atom_id",
        "type_symbol",
        "Cartn_x",
        "Cartn_y",
        "Cartn_z",
    ]
    opt = {
        "pdbx_PDB_ins_code": "",
        "label_alt_id": "",
        "occupancy": "1",
        "B_iso_or_equiv": "?",
        "pdbx_PDB_model_num": "1",
    }
    items = [data["_atom_site." + k] for k in fields]
    items.extend(data.get("_atom_site." + k, [v] * len(items[0])) for k, v in opt.items())
    first = items[-1][0]
    for c, r, res, n, e, x, y, z, ins, alt, occ, b, model in zip(*items, strict=True):
        if model == first:
            if r in MISSING:
                raise ValueError("Missing author residue number in mmCIF")
            yield c, r + ("" if ins in MISSING else ins), res, n, e, occ, b, alt, (x, y, z)


def pdb_records(text):
    """Read PDB fixed columns including four-character CHARMM residue names."""
    for line in text.splitlines():
        if line.startswith("ENDMDL") or line.strip() == "END":
            break
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        name = line[12:16].strip()
        res = line[17:21].strip()
        el = line[76:78].strip().upper()
        if not el:
            letters = re.sub("[^A-Za-z]", "", name).upper()
            el = letters[:1] if res in AA or res in WATERS or line[12] == " " else letters[:2]
        yield (
            line[21:22].strip(),
            line[22:27].strip(),
            res,
            name,
            el,
            line[54:60].strip() or "1",
            line[60:66].strip() or "?",
            line[16].strip(),
            (line[30:38], line[38:46], line[46:54]),
        )


def read_model(path):
    path = Path(path)
    raw = path.read_bytes()
    text = raw.decode("utf-8")
    if path.suffix.lower() in {".cif", ".mmcif"}:
        data = MMCIF2Dict(io.StringIO(text))
        code = data.get("_entry.id", [""])[0]
        records = cif_records(data)
    else:
        code = next((s[62:66].strip() for s in text.splitlines() if s.startswith("HEADER")), "")
        records = pdb_records(text)
    groups = defaultdict(list)
    for c, r, res, n, e, occ, b, alt, point in records:
        c = "_" if c in MISSING else c
        e = e.upper()
        if not r or not n or not e:
            raise ValueError(f"Missing atom identity at {c}:{r}")
        occ = float(occ) if occ not in MISSING else 0.0
        if occ <= 0:
            continue
        bf = None if b in MISSING else float(b)
        if not math.isfinite(occ) or (bf is not None and not math.isfinite(bf)):
            raise ValueError("Nonfinite occupancy or B factor")
        atom = Atom(c, r, res.upper(), n.upper(), "H" if e == "D" else e, occ, bf)
        groups[c, r, res].append(("" if alt in MISSING else alt, atom, tuple(map(float, point))))
    atoms = []
    coords = []
    for group in groups.values():
        alt_occ = Counter()
        for alt, a, _ in group:
            if alt:
                alt_occ[alt] += a.occ
        chosen = "A" if "A" in alt_occ else min(alt_occ, key=lambda k: (-alt_occ[k], k), default="")
        seen = set()
        for alt, a, p in group:
            if alt and alt != chosen:
                continue
            if a.name in seen:
                raise ValueError(f"Duplicate atom {a.label}")
            seen.add(a.name)
            atoms.append(a)
            coords.append(p)
    xyz = np.array(coords, dtype=float)
    if not atoms or not np.isfinite(xyz).all():
        raise ValueError(f"Empty or invalid coordinates in {path.name}")
    return Model(code.upper(), atoms, xyz, hashlib.sha256(raw).hexdigest())


@dataclass
class Entry:
    code: str
    role: str
    chains: dict[str, str]


def catalog(path=None):
    data = Path(path).read_text(encoding="utf-8-sig") if path else DEFAULT_CATALOG
    rows = csv.DictReader(io.StringIO(data))
    if rows.fieldnames != ["pdb", "role", *ROLES]:
        raise ValueError("Catalog header must be pdb,role,alpha,beta,gamma")
    entries = []
    roles = {}
    for row in rows:
        if None in row or None in row.values():
            raise ValueError("Malformed catalog row")
        code = row["pdb"].strip().upper()
        role = row["role"].strip()
        chains = {k: row[k].strip() for k in ROLES if row[k].strip()}
        if not re.fullmatch("[0-9][A-Z0-9]{3}", code) or role not in {"template", "check"}:
            raise ValueError(f"Invalid PDB code or role in {row}")
        if not chains or len(set(chains.values())) != len(chains):
            raise ValueError(f"Missing or duplicated chains for {code}")
        if code in roles and (role != "check" or roles[code] != "check"):
            raise ValueError(f"{code} may occur once as template, or as check rows only")
        roles[code] = role
        entries.append(Entry(code, role, chains))
    if not entries:
        raise ValueError("Empty reference catalog")
    return entries


def fetch(db, entries):
    db.mkdir(exist_ok=True, parents=True)
    for code in dict.fromkeys(r.code for r in entries):
        dest = db / (code + ".cif")
        if not dest.exists():
            url = f"https://files.rcsb.org/download/{code}.cif"
            with tempfile.TemporaryDirectory(dir=db) as tmp:
                p = Path(tmp) / dest.name
                with urllib.request.urlopen(url, timeout=60) as response:
                    p.write_bytes(response.read())
                if read_model(p).code != code:
                    raise ValueError(f"Unexpected RCSB entry for {code}")
                os.link(p, dest)
        model = read_model(dest)
        if model.code != code:
            raise ValueError(f"Wrong cached structure in {dest}")
        print(code, model.digest, dest)


def fit(source, target):
    """Least-squares rigid transform for row vectors, excluding reflections."""
    x, y = np.asarray(source, float), np.asarray(target, float)
    if x.shape != y.shape or x.ndim != 2 or x.shape[1] != 3 or len(x) < 3:
        raise ValueError("Need matching arrays with at least three atom pairs")
    a, b = x.mean(0), y.mean(0)
    u, s, vt = np.linalg.svd((x - a).T @ (y - b))
    if s[1] < 1e-8:
        raise ValueError("Degenerate local alignment")
    rotation = u @ np.diag([1.0, 1.0, np.linalg.det(u @ vt)]) @ vt

    def transform(point):
        return (np.asarray(point) - a) @ rotation + b

    return transform, float(np.sqrt(np.mean(np.sum((transform(x) - y) ** 2, axis=1))))


def sequence(model, chain):
    residues = {}
    for a in model.atoms:
        if a.protein and a.chain == chain and a.name == "CA":
            if a.key in residues:
                raise ValueError(f"Ambiguous C-alpha in {a.label}")
            residues[a.key] = AA[a.resname]
    if len(residues) < 15:
        raise ValueError(
            f"{model.code or 'Target'} chain {chain} has fewer than 15 protein C-alpha atoms"
        )
    return residues


def correspond(ref, target, chains, targets, min_identity):
    """Align observed residues without assuming matching sequence numbers."""
    aligner = PairwiseAligner(
        mode="global", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-0.2
    )
    mapping = {}
    changed = set()
    stats = {}
    for role in ROLES:
        if role not in chains or role not in targets:
            continue
        r = sequence(ref, chains[role])
        t = sequence(target, targets[role])
        ra, ta = list(r), list(t)
        alignment = aligner.align("".join(r.values()), "".join(t.values()))[0]
        pairs = [(ra[i], ta[j]) for i, j in alignment.indices.T if min(i, j) >= 0]
        same = sum(r[i] == t[j] for i, j in pairs)
        identity = same / max(len(pairs), 1)
        coverage = len(pairs) / min(len(ra), len(ta))
        if identity < min_identity or coverage < 0.7 or len(pairs) < 15:
            raise ValueError(
                f"{ref.code} {role} chain {chains[role]} vs {targets[role]}: "
                f"{identity:.1%} identity, {coverage:.1%} coverage, {len(pairs)} pairs"
            )
        mapping.update(pairs)
        changed.update(i for i, j in pairs if r[i] != t[j])
        stats[role] = {
            "reference": chains[role],
            "target": targets[role],
            "identity": identity,
            "coverage": coverage,
            "pairs": len(pairs),
            "mismatches": len(pairs) - same,
        }
    return mapping, changed, stats


def cv(x, p):
    """Circular variance of directions from p to neighboring heavy atoms."""
    v = x - p
    lengths = norm(v, axis=1)
    if len(v) < 10 or min(lengths) < 1e-8:
        return 0.0
    return float(1 - norm((v / lengths[:, None]).mean(axis=0)))


def backbone(model):
    return {
        (a.key, a.name): i
        for i, a in enumerate(model.atoms)
        if a.protein and a.name in {"N", "CA", "C"}
    }


def water_id(a):
    return f"{a.chain}:{a.resi}"


@dataclass
class Transfer:
    code: str
    water: str
    xyz: np.ndarray
    rmsd: float
    nfit: int
    contacts: set
    bfactor: float | None
    occ: float


def project(ref, target, entry, targets, mapping, changed, options):
    """Fit a separate backbone neighborhood around each reference oxygen."""
    ref_chains = {entry.chains[k] for k in targets if k in entry.chains}
    protein = [
        i
        for i, a in enumerate(ref.atoms)
        if a.protein and a.chain in ref_chains and a.element != "H"
    ]
    pset = set(protein)
    extra = [
        i for i, a in enumerate(ref.atoms) if i not in pset and not a.water and a.element != "H"
    ]
    tree = cKDTree(ref.xyz[protein])
    excluded = cKDTree(ref.xyz[extra]) if extra else None
    target_bb = backbone(target)
    out = []
    count = Counter()
    for water, p in zip(ref.atoms, ref.xyz, strict=True):
        if not water.water or water.element != "O" or water.occ < options.min_occ:
            continue
        count["eligible_oxygen"] += 1
        if options.max_b is not None and (water.bfactor is None or water.bfactor > options.max_b):
            continue
        if excluded and excluded.query(p)[0] <= 5.0:
            continue
        near = [protein[i] for i in tree.query_ball_point(p, 10.0)]
        if cv(ref.xyz[near], p) < 0.60:
            continue
        count["buried_proxy"] += 1
        local = {
            ref.atoms[i].key
            for i in near
            if ref.atoms[i].element in {"N", "O"} and norm(ref.xyz[i] - p) <= 3.5
        }
        if len(local) < 2 or local & changed or not local <= mapping.keys():
            continue
        count["polar"] += 1
        pairs = []
        for i in near:
            a = ref.atoms[i]
            t = target_bb.get((mapping.get(a.key), a.name))
            if t is not None:
                pairs.append((i, t))
        if len(pairs) < 15:
            continue
        ii, jj = map(list, zip(*pairs, strict=True))
        transform, rmsd = fit(ref.xyz[ii], target.xyz[jj])
        if rmsd > options.rmsd:
            continue
        out.append(
            Transfer(
                ref.code,
                water_id(water),
                transform(p),
                rmsd,
                len(pairs),
                {mapping[k] for k in local},
                water.bfactor,
                water.occ,
            )
        )
    count["transferred"] = len(out)
    return out, dict(count)


PROBE_GRIDS = ((1.2, 0.5), (1.4, 0.5), (1.4, 0.4))
PROBE_RADII = {"N": 1.55, "C": 1.70, "O": 1.52, "P": 1.80, "S": 1.80, "NA": 1.20}


def _site_points(points):
    """Normalize oxygen coordinates in Å and reject malformed input."""
    p = np.asarray(points, dtype=float)
    if p.shape == (0,):
        return p.reshape(0, 3)
    if p.ndim != 2 or p.shape[1] != 3 or not np.isfinite(p).all():
        raise ValueError("Expected an N × 3 array of finite water oxygen coordinates")
    return p


def _bulk_distance(inside, point):
    """Find the nearest exterior grid point in grid units, one plane at a time."""
    cell = np.rint(point).astype(int)
    if np.any(cell < 0) or np.any(cell >= inside.shape) or not inside[tuple(cell)]:
        return np.linalg.norm(point - cell)
    dx, dy, dz = [(np.arange(n) - x) ** 2 for n, x in zip(inside.shape, point, strict=True)]
    yz = dy[:, None] + dz
    best = np.inf
    for i in dx.argsort():
        if dx[i] >= best:
            break
        best = min(best, dx[i] + np.min(yz, where=~inside[i], initial=np.inf))
    return np.sqrt(best)


def accessibility(model, points):
    """Return distances (Å) to bulk-connected probe centers for each PROBE_GRIDS pair.

    The static, nonperiodic obstacle grid excludes waters and hydrogens. Unlisted
    elements use a 1.8 Å radius. The exterior flood uses 26-neighbor connectivity.
    """
    points = _site_points(points)
    result = np.empty((len(points), len(PROBE_GRIDS)))
    if not len(points):
        return result
    indices = [i for i, a in enumerate(model.atoms) if not a.water and a.element != "H"]
    if not indices:
        raise ValueError("The accessibility test needs non-water heavy atoms")
    xyz = model.xyz[indices]
    radii = np.array([PROBE_RADII.get(model.atoms[i].element, 1.8) for i in indices])
    origin = xyz.min(axis=0) - 6.1
    span = xyz.max(axis=0) + 6.1 - origin
    for col, (probe, step) in enumerate(PROBE_GRIDS):
        shape = np.ceil(span / step)
        if not np.isfinite(shape).all() or shape.max() > 1024 or shape.prod() > 64_000_000:
            raise ValueError("Accessibility grid too large. Use one compact, unwrapped complex.")
        blocked = np.zeros(shape.astype(int), dtype=bool)
        for p, radius in zip((xyz - origin) / step, (radii + probe) / step, strict=True):
            low = np.ceil(p - radius).astype(int)
            high = np.floor(p + radius).astype(int) + 1
            sx, sy, sz = [(np.arange(a, b) - c) ** 2 for a, b, c in zip(low, high, p, strict=True)]
            region = tuple(slice(a, b) for a, b in zip(low, high, strict=True))
            blocked[region] |= sx[:, None, None] + sy[None, :, None] + sz < radius**2
        inside = ndimage.binary_fill_holes(blocked, structure=np.ones((3, 3, 3), bool))
        for row, point in enumerate((points - origin) / step):
            result[row, col] = step * _bulk_distance(inside, point)
        del inside, blocked
    return result


def _water_partners(model):
    """Infer N/O donors from explicit H and identify possible acceptors."""
    atoms, xyz = model.atoms, model.xyz
    heavy = [i for i, atom in enumerate(atoms) if atom.element != "H"]
    tree = cKDTree(xyz[heavy])
    parents = {}
    for h, atom in enumerate(atoms):
        if atom.element != "H":
            continue
        nearby = [heavy[i] for i in tree.query_ball_point(xyz[h], 1.25)]
        same = [
            i
            for i in nearby
            if (atoms[i].chain, atoms[i].resi, atoms[i].resname)
            == (atom.chain, atom.resi, atom.resname)
        ]
        if same:
            i = min(same, key=lambda j: np.linalg.norm(xyz[j] - xyz[h]))
            if atoms[i].element in ("N", "O") and np.linalg.norm(xyz[i] - xyz[h]) >= 0.6:
                parents[h] = i
    his = {"HSD": "NE2", "HID": "NE2", "HSE": "ND1", "HIE": "ND1"}
    acceptors = {
        i
        for i, atom in enumerate(atoms)
        if atom.element == "O" or atom.name == his.get(atom.resname)
    }
    return parents, acceptors


def _dha_angle(donor, hydrogen, acceptor):
    """Compute D–H–A angles in degrees for one or more hydrogen positions."""
    u, v = donor - hydrogen, acceptor - hydrogen
    dot = np.sum(u * v, axis=-1)
    norms = np.linalg.norm(u, axis=-1) * np.linalg.norm(v, axis=-1)
    return np.degrees(np.arccos(np.clip(dot / norms, -1, 1)))


def _orient_one(model, p, near, parents, acceptors, vectors):
    atoms, xyz = model.atoms, model.xyz
    distances = {i: float(np.linalg.norm(xyz[i] - p)) for i in near}
    clashes, incoming, options, cutoffs = [], {}, [], []
    for i in near:
        element = atoms[i].element
        minimum = 2.55 if element in ("O", "N") else 2.85
        if element == "H":
            minimum = 1.50 if i in parents else 2.00
        if distances[i] < minimum:
            clashes.append(atoms[i].label)
        if i in acceptors and distances[i] <= 3.5:
            options.append(i)
        cutoffs.append(1.45 if element == "H" else (1.50 if i in acceptors else 2.00))
        if i in parents and distances[i] <= 2.5:
            j = parents[i]
            d = float(np.linalg.norm(xyz[j] - p))
            angle = float(_dha_angle(xyz[j], xyz[i], p))
            if d <= 3.5 and angle >= 135:
                incoming[j] = (j, "accept", atoms[i].label, d, distances[i], angle)
    if clashes:
        return {"clash": ", ".join(clashes), "contacts": [], "hydrogens": []}

    poses = p + vectors
    for start in range(0, len(near), 32):
        # Limit the temporary all-pairs distance matrix to 32 neighbors at a time.
        group = slice(start, start + 32)
        clear = cdist(poses.reshape(-1, 3), xyz[near[group]]) >= cutoffs[group]
        poses = poses[clear.reshape(len(poses), -1).all(axis=1)]
        if not len(poses):
            return {"clash": "no H orientation", "contacts": [], "hydrogens": []}

    def score(bonds):
        residues = {(atoms[j].chain, atoms[j].resi) for j, *_ in bonds}
        return len(residues), len(bonds), sum(bond[-1] for bond in bonds)

    best, pose = list(incoming.values()), 0
    for n in (1, 2):
        for partners in combinations(options, n):
            good = np.ones(len(poses), dtype=bool)
            total = np.zeros(len(poses))
            donated = []
            for h, j in enumerate(partners):
                angle = _dha_angle(p, poses[:, h], xyz[j])
                ha = np.linalg.norm(poses[:, h] - xyz[j], axis=1)
                good &= (angle >= 135) & (ha <= 2.5)
                total += angle
                donated.append((h, j, ha, angle))
            if not good.any():
                continue
            k = int(np.argmax(np.where(good, total, -np.inf)))
            bonds = [b for j, b in incoming.items() if j not in partners]
            for h, j, ha, angle in donated:
                bonds.append(
                    (j, "donate", f"H{h + 1}", distances[j], float(ha[k]), float(angle[k]))
                )
            if score(bonds) > score(best):
                best, pose = bonds, k
    contacts = [
        {
            "atom": atoms[j].label,
            "role": role,
            "hydrogen": h,
            "distance_A": d,
            "ha_A": ha,
            "angle_deg": a,
        }
        for j, role, h, d, ha, a in best
    ]
    return {"clash": "", "contacts": contacts, "hydrogens": poses[pose].tolist()}


def orientations(model, points):
    """Screen 16,384 rigid TIP3 rotations at each oxygen site independently.

    Roles refer to the trial water. Only explicit target donor hydrogens count.
    The fixed-target geometric screen does not estimate binding energy or occupancy.
    """
    points = _site_points(points)
    if not len(points):
        return []
    parents, acceptors = _water_partners(model)
    tree = cKDTree(model.xyz)
    half_hh = 1.5139 / 2
    offset = np.sqrt(0.9572**2 - half_hh**2)
    template = np.array([[offset, half_hh, 0], [offset, -half_hh, 0]])
    vectors = template @ Rotation.random(16384, random_state=430).as_matrix()
    return [
        _orient_one(model, p, sorted(tree.query_ball_point(p, 4.15)), parents, acceptors, vectors)
        for p in points
    ]


def pocket_seeds(target, ref, alpha_chain, mapping, gdp_chain, loop):
    """Report individual GDP-proximal oxygen transfers, without merging or refinement.

    Superpose the reference alpha subunit on the target P-loop. A second
    alignment uses the protein and GDP around each observed oxygen. The
    displacement between the two transfers measures alignment sensitivity.
    """
    alpha = {src: dst for src, dst in mapping.items() if src[0] == alpha_chain}
    chains = {dst[0] for dst in alpha.values()}
    if len(chains) != 1 or len(set(alpha.values())) != len(alpha):
        raise ValueError("Expected a one-to-one Gα alignment to one target chain")
    target_alpha = chains.pop()
    lo, hi = loop
    if hi <= lo:
        raise ValueError("Specify at least two consecutive P-loop residues")

    def nucleotide(model, chain, allow_separate_chain=False):
        groups = {}
        for i, a in enumerate(model.atoms):
            if a.resname != "GDP" or a.element == "H" or a.occ <= 0:
                continue
            group = groups.setdefault((a.chain, a.resi), {})
            if a.name in group:
                raise ValueError(f"{model.code}: duplicate GDP atom {a.label}")
            group[a.name] = i
        keys = [key for key in groups if key[0] == chain]
        if not keys and allow_separate_chain and len(groups) == 1:
            keys = list(groups)
        if len(keys) != 1:
            raise ValueError(f"{model.code}: expected one GDP for chain {chain}")
        atoms = groups[keys[0]]
        if len(atoms) != 28 or not {"PA", "PB"}.issubset(atoms):
            raise ValueError(f"{model.code}: expected 28 GDP heavy atoms including PA and PB")
        return atoms

    rgdp = nucleotide(ref, alpha_chain, allow_separate_chain=True)
    tgdp = nucleotide(target, gdp_chain)
    if rgdp.keys() != tgdp.keys():
        raise ValueError("GDP atom names must agree between the reference and target")

    def protein(model, residues):
        return {
            (a.chain, a.resi, a.name): i
            for i, a in enumerate(model.atoms)
            if not a.water
            and a.resname != "GDP"
            and a.element != "H"
            and (a.chain, a.resi) in residues
        }

    src = protein(ref, alpha)
    dst = protein(target, set(alpha.values()))
    linked = {}
    for (chain, resi, name), i in src.items():
        key = (*alpha[chain, resi], name)
        if key in dst:
            linked[key] = i, dst[key]

    def superpose(pairs):
        if len(pairs) < 3:
            raise ValueError(f"{ref.code}: insufficient local fit atoms")
        left, right = zip(*pairs, strict=True)
        return fit(ref.xyz[list(left)], target.xyz[list(right)])

    backbone = ("N", "CA", "C")
    loop_pairs = []
    for n in range(lo, hi + 1):
        for name in backbone:
            key = (target_alpha, str(n), name)
            if key not in linked:
                raise ValueError(f"{ref.code}: missing aligned P-loop atom {key}")
            loop_pairs.append(linked[key])
    for model, gdp, side in ((ref, rgdp, 0), (target, tgdp, 1)):
        bb = model.xyz[[pair[side] for pair in loop_pairs]]
        phosphorus = model.xyz[[gdp["PA"], gdp["PB"]]]
        if norm(bb[:, None] - phosphorus, axis=-1).min() > 8:
            raise ValueError(f"{model.code}: selected GDP is far from the P-loop")
    transfer, rmsd = superpose(loop_pairs)

    polar = [(name, i) for name, i in rgdp.items() if ref.atoms[i].element in {"O", "N"}]
    heavy = np.array([i for i, a in enumerate(target.atoms) if a.element != "H"])
    solute = np.array([i for i in heavy if not target.atoms[i].water])
    ref_indices = [pair[0] for pair in linked.values()]
    keys = list(linked)
    rows = []
    for atom, q in zip(ref.atoms, ref.xyz, strict=True):
        if atom.resname != "HOH" or atom.element != "O" or not atom.occ > 0:
            continue
        contacts = sorted((norm(ref.xyz[i] - q), name) for name, i in polar)
        if not contacts or contacts[0][0] > 3.5:
            continue
        nearby = {
            keys[j][:2] for j in np.flatnonzero(norm(ref.xyz[ref_indices] - q, axis=1) <= 5.0)
        }
        local = [pair for key, pair in linked.items() if key[:2] in nearby and key[2] in backbone]
        # Exclude interchangeable nonbridging phosphate oxygen labels.
        local.extend(
            (i, tgdp[name])
            for name, i in rgdp.items()
            if name not in {"O1A", "O2A", "O1B", "O2B", "O3B"} and norm(ref.xyz[i] - q) <= 5.0
        )
        second, local_rmsd = superpose(local)
        seed = transfer(q)
        distances = norm(target.xyz - seed, axis=1)
        h = heavy[distances[heavy].argmin()]
        s = solute[distances[solute].argmin()]
        rows.append(
            {
                "reference": ref.code,
                "water": atom.chain + atom.resi,
                "water_chain": atom.chain,
                "water_resi": atom.resi,
                "occupancy": atom.occ,
                "B_A2": atom.bfactor,
                "source_GDP_contacts_A": " / ".join(
                    f"{name} {d:.3f}" for d, name in contacts if d <= 3.5
                ),
                "loop_RMSD_A": float(rmsd),
                "local_RMSD_A": float(local_rmsd),
                "local_fit_atoms": len(local),
                "shift_A": float(norm(seed - second(q))),
                "x_A": float(seed[0]),
                "y_A": float(seed[1]),
                "z_A": float(seed[2]),
                "nearest_heavy": target.atoms[h].label,
                "nearest_heavy_A": float(distances[h]),
                "nearest_solute": target.atoms[s].label,
                "nearest_solute_A": float(distances[s]),
            }
        )
    return rows


def clusters(transfers, radius, minimum):
    """Complete mutual-nearest groups. Each template may vote once per site."""
    groups = defaultdict(list)
    for i, w in enumerate(transfers):
        groups[w.code].append(i)
    adjacency = defaultdict(set)
    for a, b in combinations(groups.values(), 2):
        distances = cdist([transfers[i].xyz for i in a], [transfers[j].xyz for j in b])
        reverse = distances.argmin(axis=0)
        for k, nearest in enumerate(distances.argmin(axis=1)):
            if reverse[nearest] != k or distances[k, nearest] > radius:
                continue
            i, j = a[k], b[nearest]
            if len(transfers[i].contacts & transfers[j].contacts) < 2:
                continue
            adjacency[i].add(j)
            adjacency[j].add(i)

    # Maximal cliques, with pivoting. An A–B–C chain cannot count as three votes.
    def visit(group, left, done):
        if not left and not done:
            if len(group) >= minimum:
                yield sorted(group)
            return
        pivot = max(sorted(left | done), key=lambda i: len(left & adjacency[i]))
        for i in sorted(left - adjacency[pivot]):
            yield from visit(group + [i], left & adjacency[i], done & adjacency[i])
            done.add(i)
            left.remove(i)

    emitted = set()
    for indices in visit([], set(adjacency), set()):
        # If a third crystal sees a different set of polar neighbors,
        # keep coherent subgroups instead of discarding a valid pair.
        by_pair = defaultdict(set)
        for i in indices:
            for signature in combinations(sorted(transfers[i].contacts), 2):
                by_pair[signature].add(i)
        groups_by_contacts = {frozenset(ids) for ids in by_pair.values() if len(ids) >= minimum}
        for ids in sorted(groups_by_contacts, key=lambda group: (-len(group), sorted(group))):
            if ids in emitted or any(ids < other for other in groups_by_contacts):
                continue
            emitted.add(ids)
            yield [transfers[i] for i in sorted(ids)]


def target_candidates(target, targets, groups):
    """Check consensus positions against the complete target including its ligands."""
    xyz = target.xyz
    atoms = target.atoms
    tree = cKDTree(xyz)
    chains = set(targets.values())
    labels = {
        a.key: f"{a.chain}:{AA[a.resname]}{a.resi}" for a in atoms if a.protein and a.name == "CA"
    }
    rows = []
    failures = Counter()
    for group in groups:
        points = np.array([u.xyz for u in group])
        p = points.mean(axis=0)
        within = tree.query_ball_point(p, 10.0)
        ii = [
            i
            for i in within
            if atoms[i].chain in chains and atoms[i].protein and atoms[i].element != "H"
        ]
        variance = cv(xyz[ii], p)
        close = [(atoms[i], norm(xyz[i] - p)) for i in within if atoms[i].element != "H"]
        if variance < 0.60:
            failures["exposed_proxy"] += 1
            continue
        if any(
            d <= 5 and a.resname in {"GDP", "GTP", "GNP", "GSP", "GTPG", "GTPA"} for a, d in close
        ):
            failures["nucleotide"] += 1
            continue
        polar = {
            a.key
            for a, d in close
            if a.protein and a.chain in chains and a.element in {"N", "O"} and d <= 3.5
        }
        shared = polar.intersection(*(u.contacts for u in group))
        if len(shared) < 2:
            failures["contacts"] += 1
            continue
        if any(
            d < (2.60 if a.water else 2.55 if a.element in {"N", "O"} else 2.85) for a, d in close
        ):
            failures["clash"] += 1
            continue
        rows.append(
            {
                "point": p,
                "group": group,
                "shared": shared,
                "polar": " ".join(sorted(labels[k] for k in shared)),
                "cv": variance,
                "span": float(cdist(points, points).max()),
            }
        )
    return rows, dict(failures)


def classify(target, rows, directional):
    points = [r["point"] for r in rows]
    depths = accessibility(target, points)
    tests = orientations(target, points) if directional else [None] * len(rows)
    for row, depth, pose in zip(rows, depths, tests, strict=True):
        row.update(depth=depth, pose=pose)
        if min(depth) <= 2:
            reason = "bulk_accessible"
        elif pose is not None and pose["clash"]:
            reason = "hydrogen_clash"
        elif pose is not None and len(pose["contacts"]) < 2:
            reason = "few_eligible_h_bonds"
        else:
            reason = "accepted"
        row["reason"] = reason
    accepted = []
    for row in sorted(
        rows, key=lambda u: (-len(u["group"]), u["span"], max(w.rmsd for w in u["group"]))
    ):
        if row["reason"] != "accepted":
            continue
        if any(norm(row["point"] - q) < 2.60 for q in accepted):
            row["reason"] = "near_higher_ranked_site"
        else:
            accepted.append(row["point"])
    for i, row in enumerate((r for r in rows if r["reason"] == "accepted"), 1):
        row["site"] = i
    return [r for r in rows if r["reason"] == "accepted"]


def independent_checks(target, rows, ref, entry, mapping, changed, options):
    """Map an accepted site back to a check crystal using a new local fit."""
    inverse = {v: k for k, v in mapping.items()}
    tb = backbone(target)
    rb = backbone(ref)
    water = [i for i, a in enumerate(ref.atoms) if a.water and a.element == "O"]
    for row in rows:
        shared = row["shared"]
        if not shared <= inverse.keys() or any(inverse[k] in changed for k in shared):
            continue
        chains = {k[0] for k in shared}
        pairs = []
        for (key, name), i in tb.items():
            if key[0] not in chains or norm(target.xyz[i] - row["point"]) > 10:
                continue
            j = rb.get((inverse.get(key), name))
            if j is not None:
                pairs.append((i, j))
        if len(pairs) < 15 or not water:
            continue
        left, right = map(list, zip(*pairs, strict=True))
        transform, rmsd = fit(target.xyz[left], ref.xyz[right])
        distances = norm(ref.xyz[water] - transform(row["point"]), axis=1)
        k = int(distances.argmin())
        d = float(distances[k])
        a = ref.atoms[water[k]]
        yield {
            "site": row["site"],
            "pdb": entry.code,
            "chains": " ".join(sorted({inverse[q][0] for q in shared})),
            "water": water_id(a),
            "distance_A": d,
            "local_rmsd_A": rmsd,
            "B_A2": a.bfactor,
            "occupancy": a.occ,
            "matched": (d <= options.radius and rmsd <= options.rmsd),
        }


def crop_number(x):
    return round(float(x), 6) if isinstance(x, (float, np.floating)) else x


def table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=fields)
        writer.writeheader()
        for r in rows:
            writer.writerow({k: crop_number(v) for k, v in r.items()})


def coords(point):
    return dict(zip(("x_A", "y_A", "z_A"), map(float, point), strict=True))


def results(row):
    pose = row["pose"]
    return dict(
        site=row.get("site", ""),
        reason=row["reason"],
        **coords(row["point"]),
        support=len(row["group"]),
        sources=" ".join(w.code + ":" + w.water for w in row["group"]),
        spread_A=row["span"],
        max_rmsd_A=max(w.rmsd for w in row["group"]),
        cv=row["cv"],
        shared_residues=row["polar"],
        bulk_12_05_A=row["depth"][0],
        bulk_14_05_A=row["depth"][1],
        bulk_14_04_A=row["depth"][2],
        H_bonds=len(pose["contacts"]) if pose else "",
        clash=pose["clash"] if pose else "",
        check_PDBs=" ".join(sorted(row.get("confirmed", []))),
    )


def pdb_water(i, n, chain, point):
    xyz = "".join(f"{v:8.3f}" for v in point)
    if not (1 <= i <= 99999 and 1 <= n <= 9999 and len(xyz) == 24 and len(chain) == 1):
        raise ValueError("Site cannot be represented in fixed PDB columns")
    return f"HETATM{i:5}  O   HOH {chain}{n:4}    {xyz}  1.00  0.00           O  "


def write_sites(out, sites, options):
    markers = ["REMARK   1 MODELLED WATER OXYGENS. UNIT OCCUPANCY IS A PLACEHOLDER."]
    markers.extend(pdb_water(r["site"], r["site"], "W", r["point"]) for r in sites)
    (out / "sites.pdb").write_text("\n".join(markers + ["END", ""]))
    if options.append_chain is None:
        return
    chain = options.append_chain
    if options.target.suffix.lower() not in {".pdb", ".ent"} or options.strip_waters:
        raise ValueError("--append-chain requires an unstripped single-model PDB")
    if not re.fullmatch("[A-Za-z0-9]", chain):
        raise ValueError("Use one alphanumeric water chain ID")
    text = options.target.read_text()
    lines = text.splitlines()
    if any(s.startswith(("MODEL ", "ENDMDL", "MASTER")) for s in lines):
        raise ValueError("Use sites.pdb for structures with MODEL/ENDMDL or MASTER records")
    records = [s for s in lines if s.startswith(("ATOM  ", "HETATM", "TER   "))]
    if any(s[21:22] == chain for s in records):
        raise ValueError("Choose an unused chain identifier")
    serial = max(int(s[6:11]) for s in records if s[6:11].strip())
    pos = next(
        (i for i, s in enumerate(lines) if s.startswith("CONECT") or s.strip() == "END"), len(lines)
    )
    lines[pos:pos] = [pdb_water(serial + r["site"], r["site"], chain, r["point"]) for r in sites]
    (out / "hydrated.pdb").write_text("\n".join(lines) + "\n")


SITE_FIELDS = [
    "site",
    "reason",
    "x_A",
    "y_A",
    "z_A",
    "support",
    "sources",
    "spread_A",
    "max_rmsd_A",
    "cv",
    "shared_residues",
    "bulk_12_05_A",
    "bulk_14_05_A",
    "bulk_14_04_A",
    "H_bonds",
    "clash",
    "check_PDBs",
]


def parse_chains(tokens):
    result = {}
    for token in tokens:
        role, _, chain = token.partition("=")
        if role not in ROLES or not chain or role in result or chain in result.values():
            raise ValueError("Specify distinct chains as alpha=A beta=B gamma=C, or a subset")
        result[role] = chain
    return result


def to_json(obj):
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, Path):
        return obj.name
    raise TypeError(f"Unexpected result type {type(obj)}")


def run(options, entries, out):
    targets = parse_chains(options.chains)
    target = read_model(options.target)
    if options.exclude_id is not None and not re.fullmatch(r"[0-9][A-Z0-9]{3}", options.exclude_id):
        raise ValueError("Expected one four-character PDB ID to exclude")
    if options.strip_waters:
        target = target.dry()
    for chain in targets.values():
        sequence(target, chain)
    for chain in targets.values() if options.directional else []:
        nums = Counter(a.element for a in target.atoms if a.protein and a.chain == chain)
        if nums["H"] < 0.5 * (sum(nums.values()) - nums["H"]):
            raise ValueError(
                "--directional needs a protonated, all-atom target. Omit it for heavy atoms."
            )
    if options.gdp_chain and "alpha" not in targets:
        raise ValueError("GDP seeds require an alpha chain")
    meta = {
        "version": VERSION,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "biopython": Bio.__version__,
        "options": vars(options),
        "target_sha256": target.digest,
        "target_id": target.code,
        "reference_runs": [],
        "skipped": [],
        "catalog": [vars(e) for e in entries],
    }
    refs = {}
    transfers = []
    checks = []
    seeds = []
    used = Counter()
    for entry in entries:
        if not targets.keys() & entry.chains.keys():
            continue
        code = entry.code
        if code in {target.code, options.exclude_id}:
            meta["skipped"].append(code + " (target or excluded)")
            continue
        if entry.role == "check" and options.no_checks:
            continue
        if code not in refs:
            filename = options.db / (code + ".cif")
            if not filename.is_file():
                raise ValueError(
                    f"Missing {filename}. Run the fetch command for this catalog first."
                )
            ref = read_model(filename)
            if ref.code != code:
                raise ValueError(f"Expected {code}, found {ref.code}")
            refs[code] = ref
        ref = refs[code]
        if target.digest == ref.digest:
            raise ValueError("Reference is identical to target")
        mapping, changed, stats = correspond(ref, target, entry.chains, targets, options.identity)
        detail = {"pdb": code, "role": entry.role, "sha256": ref.digest, "alignments": stats}
        meta["reference_runs"].append(detail)
        if entry.role == "check":
            checks.append((ref, entry, mapping, changed))
            continue
        used.update(stats.keys())
        hits, detail["screen"] = project(ref, target, entry, targets, mapping, changed, options)
        transfers.extend(hits)
        if options.gdp_chain and "alpha" in entry.chains:
            seeds.extend(
                pocket_seeds(
                    target, ref, entry.chains["alpha"], mapping, options.gdp_chain, options.loop
                )
            )
    for role in targets:
        if used[role] < options.support:
            raise ValueError(
                f"{role}: only {used[role]} eligible template entries. Need {options.support}. Check the catalog and target ID."
            )
    rows, meta["rejections"] = target_candidates(
        target, targets, clusters(transfers, options.radius, options.support)
    )
    accepted = classify(target, rows, options.directional)
    verification = [
        v for args in checks for v in independent_checks(target, accepted, *args, options)
    ]
    for r in accepted:
        r["confirmed"] = {c["pdb"] for c in verification if c["site"] == r["site"] and c["matched"]}
    table(
        out / "transfers.csv",
        [
            "pdb",
            "water",
            "x_A",
            "y_A",
            "z_A",
            "local_rmsd_A",
            "fit_atoms",
            "B_A2",
            "occupancy",
            "mapped_contacts",
        ],
        (
            dict(
                pdb=u.code,
                water=u.water,
                **coords(u.xyz),
                local_rmsd_A=u.rmsd,
                fit_atoms=u.nfit,
                B_A2=u.bfactor,
                occupancy=u.occ,
                mapped_contacts=" ".join(f"{c}:{n}" for c, n in sorted(u.contacts)),
            )
            for u in transfers
        ),
    )
    table(out / "candidates.csv", SITE_FIELDS, map(results, rows))
    table(out / "sites.csv", SITE_FIELDS, map(results, accepted))
    table(
        out / "checks.csv",
        [
            "site",
            "pdb",
            "chains",
            "water",
            "distance_A",
            "local_rmsd_A",
            "B_A2",
            "occupancy",
            "matched",
        ],
        verification,
    )
    write_sites(out, accepted, options)
    if options.gdp_chain:
        if not seeds:
            raise ValueError("No GDP-proximal waters in the selected templates")
        table(out / "gdp_seeds.csv", list(seeds[0]), seeds)
    if options.directional:
        poses = [dict(sources=results(r)["sources"], site=r.get("site"), **r["pose"]) for r in rows]
        (out / "orientations.json").write_text(
            json.dumps(poses, indent=2, allow_nan=False, default=to_json) + "\n"
        )
    meta.update(
        counts={
            "transfers": len(transfers),
            "candidates": len(rows),
            "accepted": len(accepted),
            "gdp_seeds": len(seeds),
            "by_reason": dict(Counter(r["reason"] for r in rows)),
        }
    )
    (out / "run.json").write_text(
        json.dumps(meta, indent=2, allow_nan=False, default=to_json) + "\n"
    )
    return meta["counts"]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=f"GiWat {VERSION}")
    subs = parser.add_subparsers(dest="action", required=True)
    subs.add_parser("catalog", help="Print the built-in CSV reference list")
    download = subs.add_parser("fetch", help="Download missing reference mmCIF files from RCSB")
    predict = subs.add_parser("predict", help="Identify recurrent shielded water sites offline")
    for p in (download, predict):
        p.add_argument(
            "--db", type=Path, default=Path("cache"), help="Local directory of PDB_ID.cif files"
        )
        p.add_argument("--catalog", type=Path, help="Override the built-in CSV reference list")
    predict.add_argument("--target", type=Path, required=True, help="Target PDB or mmCIF")
    predict.add_argument(
        "--chains",
        nargs="+",
        required=True,
        help="Target author chains, e.g. alpha=A beta=B gamma=C",
    )
    predict.add_argument("--out", type=Path, required=True, help="New output directory")
    predict.add_argument(
        "--directional",
        action="store_true",
        help="Require two simultaneous hydrogen bonds on a protonated target",
    )
    predict.add_argument(
        "--strip-waters",
        action="store_true",
        help="Ignore all existing target waters for a recovery experiment",
    )
    predict.add_argument("--no-checks", action="store_true", help="Skip check structures")
    predict.add_argument(
        "--exclude-id", type=str.upper, help="Omit source PDB ID for a target without header"
    )
    predict.add_argument(
        "--append-chain", metavar="CHAIN", help="Also write hydrated.pdb using an unused chain"
    )
    predict.add_argument(
        "--support", type=int, default=2, help="Minimum distinct PDB entries, default 2"
    )
    predict.add_argument(
        "--min-occ", type=float, default=1.0, help="Minimum template occupancy, default 1"
    )
    predict.add_argument(
        "--max-b", type=float, help="Optional ceiling on template water B factors (Å²)"
    )
    predict.add_argument(
        "--radius",
        type=float,
        default=1.0,
        help="Maximum inter-template oxygen spread in Å, default 1",
    )
    predict.add_argument(
        "--rmsd", type=float, default=1.0, help="Maximum backbone RMSD in Å, default 1"
    )
    predict.add_argument(
        "--identity", type=float, default=0.75, help="Required pairwise identity, default 0.75"
    )
    predict.add_argument(
        "--gdp-chain", help="Also transfer unrefined GDP seeds to this target GDP chain"
    )
    predict.add_argument(
        "--loop",
        type=int,
        nargs=2,
        default=(40, 48),
        help="Target Gα P-loop bounds inclusive, default 40 48",
    )
    opts = parser.parse_args(argv)
    if opts.action == "catalog":
        print(DEFAULT_CATALOG, end="")
        return
    try:
        entries = catalog(opts.catalog)
        if opts.action == "fetch":
            fetch(opts.db, entries)
            return
        if opts.support < 2 or not (0 < opts.min_occ <= 1 and 0 < opts.identity <= 1):
            raise ValueError("Need support ≥2 and occupancy and identity in (0,1]")
        if not all(
            v is None or (math.isfinite(v) and v > 0) for v in [opts.max_b, opts.radius, opts.rmsd]
        ):
            raise ValueError("Distance, RMSD and B-factor limits must be positive and finite")
        if opts.out.exists():
            raise ValueError(f"Output already exists: {opts.out}")
        opts.out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=opts.out.parent) as tmp:
            scratch = Path(tmp) / "output"
            scratch.mkdir()
            counts = run(opts, entries, scratch)
            scratch.rename(opts.out)
        print(
            f"{counts['transfers']} transfers, {counts['candidates']} candidates, {counts['accepted']} shielded sites. Results in {opts.out}"
        )
        if opts.gdp_chain:
            print(f"{counts['gdp_seeds']} unrefined GDP seeds in a separate table.")
    except (KeyError, OSError, ValueError, IndexError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
