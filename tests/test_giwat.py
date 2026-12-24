"""Offline tests with synthetic coordinates. Run with unittest discover -s tests."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.spatial.transform import Rotation

import giwat as gw


def transfer(code, x, water="B:1", res=("a", "b")):
    return gw.Transfer(code, water, np.array([x, 0.0, 0.0]), 0.1, 15, set(res), 15.0, 1.0)


def protein(chain, offset, sequence):
    atoms = [
        gw.Atom(chain, str(i + offset), r, "CA", "C", 1.0, 10.0) for i, r in enumerate(sequence)
    ]
    return gw.Model("", atoms, np.zeros((len(atoms), 3)), "")


class AlignmentTests(unittest.TestCase):
    def test_fit_no_reflection(self):
        xyz = np.array([[0.0, 0.0, 0.0], [1, 0, 0], [0, 2, 0], [0, 0, 3]])
        mat = Rotation.from_rotvec([0.2, 0.1, -0.9]).as_matrix()
        mapped = xyz @ mat + [12, 4, 7]
        f, rmsd = gw.fit(xyz, mapped)
        np.testing.assert_allclose(f(xyz), mapped, atol=1e-9)
        self.assertLess(rmsd, 1e-9)
        self.assertGreater(gw.fit(xyz, xyz * [-1, 1, 1])[1], 0.1)
        with self.assertRaises(ValueError):
            gw.fit(xyz * 0, mapped)

    def test_alignment_across_gap_and_offset(self):
        seq = [
            "MET",
            "GLY",
            "ALA",
            "HIS",
            "PHE",
            "LYS",
            "THR",
            "SER",
            "ASP",
            "CYS",
            "TRP",
            "VAL",
            "PRO",
            "ASN",
            "TYR",
            "ILE",
            "ARG",
            "GLU",
        ]
        r = protein("X", 80, seq)
        t = protein("B", 5, seq[:3] + ["HSE"] + seq[4:9] + seq[10:])
        mapped, changed, _ = gw.correspond(r, t, {"beta": "X"}, {"beta": "B"}, 0.75)
        self.assertEqual(mapped["X", "83"], ("B", "8"))
        self.assertNotIn(("X", "89"), mapped)
        self.assertEqual(mapped["X", "90"], ("B", "14"))
        self.assertFalse(changed)
        with self.assertRaises(ValueError):
            gw.correspond(r, protein("B", 1, ["ARG"] * 18), {"beta": "X"}, {"beta": "B"}, 0.75)

    def test_only_local_neighborhood_drives_transfer(self):
        # Far residues deliberately undergo a different rigid motion.
        atoms = []
        coords = []
        for n, point in enumerate(np.vstack((np.eye(3), -np.eye(3))) * 3):
            for name, shift in zip(("N", "CA", "C"), np.eye(3) * 0.12, strict=True):
                atoms.append(gw.Atom("A", str(n), "GLY", name, name[0], 1.0, 10.0))
                coords.append(point + shift)
        atoms.append(gw.Atom("A", "7", "GLY", "N", "N", 1.0, 10.0))
        coords.append([44.0, 20.0, 1.0])
        x = np.array(coords)
        water = gw.Atom("W", "888", "HOH", "O", "O", 1.0, 20.0)
        r = gw.Model("1ABC", atoms + [water], np.vstack((x, [0.0, 0.0, 0.0])), "")
        y = x @ Rotation.from_rotvec([0.2, 0.3, 0.5]).as_matrix() + [4, 6, 9]
        y[-1] += 100
        t = gw.Model("", atoms, y, "")
        mapping = {a.key: a.key for a in atoms}

        def project(changed):
            return gw.project(
                r,
                t,
                gw.Entry("1ABC", "template", {"alpha": "A"}),
                {"alpha": "A"},
                mapping,
                changed,
                SimpleNamespace(rmsd=1.0, min_occ=1.0, max_b=None),
            )[0]

        hits = project(set())
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0].nfit, 18)
        np.testing.assert_allclose(hits[0].xyz, [4, 6, 9], atol=1e-8)
        self.assertFalse(project({("A", "3")}))


class ConsensusTests(unittest.TestCase):
    def test_distinct_crystals_and_nearest_only(self):
        hits = [transfer("a", 0), transfer("a", 0.2, "B:2"), transfer("b", 0.005)]
        groups = list(gw.clusters(hits, 1.0, 2))
        self.assertEqual([[x.water for x in g] for g in groups], [["B:1", "B:1"]])
        self.assertFalse(list(gw.clusters(hits, 1.0, 3)))
        self.assertFalse(list(gw.clusters([], 1.0, 2)))

    def test_no_single_linkage_chaining(self):
        hits = [transfer("a", 0), transfer("b", 0.8), transfer("c", 1.4)]
        self.assertFalse(list(gw.clusters(hits, 1.0, 3)))
        self.assertEqual(len(list(gw.clusters(hits, 1.0, 2))), 2)
        hits[2] = transfer("c", 0.4)
        groups = list(gw.clusters(hits, 1.0, 3))
        self.assertEqual(len(groups), 1)
        self.assertEqual(len(groups[0]), 3)

    def test_common_contacts_required(self):
        self.assertFalse(
            list(gw.clusters([transfer("a", 0), transfer("b", 0.1, res=("a", "c"))], 1.0, 2))
        )

    def test_duplicate_entry_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "dup.csv"
            f.write_text(gw.DEFAULT_CATALOG + "6CRK,template,,B,\n")
            with self.assertRaises(ValueError):
                gw.catalog(f)
        with self.assertRaises(ValueError):
            gw.parse_chains(["beta=B", "gamma=B"])

    def test_reject_substituting_filenames_for_pdb_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "bad.csv"
            f.write_text("pdb,role,alpha,beta,gamma\n../x,template,,B,\n")
            with self.assertRaises(ValueError):
                gw.catalog(f)


class StructureTests(unittest.TestCase):
    def test_pdb_round_trip_and_no_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "oxygen.pdb"
            original = gw.pdb_water(9, 52, "V", [-1.125, 0.125, 1.25]) + "\nEND\n"
            p.write_text(original)
            m = gw.read_model(p)
            self.assertEqual(m.atoms[0].key, ("V", "52"))
            self.assertTrue(m.atoms[0].water)
            np.testing.assert_allclose(m.xyz, [[-1.125, 0.125, 1.25]])
            with self.assertRaisesRegex(ValueError, "unused"):
                gw.write_sites(
                    Path(tmp), [], SimpleNamespace(append_chain="V", target=p, strip_waters=False)
                )
            self.assertEqual(p.read_text(), original)
        with self.assertRaises(ValueError):
            gw.pdb_water(1, 1, "V", [10000.0, 0.0, 1.0])

    def test_alternate_conformers_insertion_and_first_model(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "test.pdb"
            lines = []
            for alt, x in [("B", 2.0), ("A", 3.0)]:
                line = gw.pdb_water(2, 100, "A", [x, 0, 0])
                lines.append(line[:16] + alt + line[17:26] + "B" + line[27:])
            f.write_text(
                "\n".join(["MODEL        1", *lines, "ENDMDL", "MODEL        2", *lines, "ENDMDL"])
            )
            m = gw.read_model(f)
            self.assertEqual(len(m.atoms), 1)
            self.assertEqual(m.atoms[0].resi, "100B")
            self.assertEqual(m.xyz[0, 0], 3.0)

    def test_directional_contact_and_clash(self):
        atoms = [
            gw.Atom("A", "1", "SER", "OG", "O", 1.0, 20.0),
            gw.Atom("A", "1", "SER", "HG", "H", 1.0, 20.0),
        ]
        model = gw.Model("", atoms, np.array([[2.8, 0.0, 0.0], [1.84, 0.0, 0.0]]), "")
        contact, clash = gw.orientations(model, [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
        self.assertTrue(contact["contacts"])
        self.assertTrue(clash["clash"])
        np.testing.assert_allclose(np.linalg.norm(contact["hydrogens"], axis=1), 0.9572, atol=1e-8)

    def test_probe_empty_and_oversized(self):
        m = protein("A", 1, ["ALA"] * 2)
        self.assertEqual(gw.accessibility(m, []).shape, (0, 3))
        m.xyz[0, 0] = 1000
        with self.assertRaisesRegex(ValueError, "grid too large"):
            gw.accessibility(m, [[0.0, 0.0, 0.0]])
