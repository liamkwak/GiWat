# How GiWat selects water sites

## Target structure

Use a compact, unwrapped structure before adding bulk solvent. Keep binding partners, ligands and structural waters in place so GiWat can check for clashes. GiWat reads the first model and prefers alternate location A. Use `_` for a blank chain ID.

To include oxygen markers in a copy of a single-model PDB, use `--append-chain V` with an unused chain ID. This writes `hydrated.pdb` and requires a PDB without MODEL or MASTER records. Omit `--strip-waters` when appending.

## References

The default [catalog](../references.csv) uses [6CRK](https://www.rcsb.org/structure/6CRK) and [1GP2](https://www.rcsb.org/structure/1GP2) as templates. [1OMW](https://www.rcsb.org/structure/1OMW) and [1TBG](https://www.rcsb.org/structure/1TBG) serve as checks after site selection. A match in a check structure never adds to template support.

GiWat skips the target's own PDB ID. If preparation removed the header, specify the original entry with `--exclude-id`. Each requested subunit needs at least two eligible templates after exclusions.

To change the references, copy `references.csv` and pass `--catalog my-references.csv` to both `fetch` and `predict`. Otherwise GiWat uses the built-in list. Use one row per template and separate rows for different copies of a check chain. `--db` changes the cache directory.

## Local alignment

GiWat aligns the observed Cα sequences for each subunit. The defaults require at least 15 paired residues, 75% identity and 70% coverage of the shorter sequence.

For each fully occupied template water, GiWat looks for N or O contacts within 3.5 Å to at least two residues. It skips waters with unmapped or substituted contact residues, or with other ligands or unselected partners within 5 Å. The circular variance of directions to protein heavy atoms within 10 Å must be at least 0.60 in both the template and target.

Each oxygen gets its own least-squares fit using corresponding backbone N, Cα and C atoms within 10 Å. The fit needs at least 15 atom pairs and an RMSD of at most 1 Å. `transfers.csv` lists the waters that passed.

## Site selection

Transferred oxygens must be mutual nearest neighbors within 1 Å across distinct templates. Every pair in a group must agree. GiWat averages the coordinates and requires the templates and target to share at least two polar residue contacts.

GiWat excludes positions within 5 Å of recognized guanine nucleotides. The minimum distances to target atoms are 2.55 Å for N or O, 2.85 Å for other heavy atoms and 2.60 Å for existing waters.

The solvent test measures the distance to the nearest probe center reachable from bulk solvent on three grids. The probe radius and grid spacing pairs in Å are (1.2, 0.5), (1.4, 0.5) and (1.4, 0.4). A site must be more than 2 Å from bulk on all three grids. For sites closer than 2.60 Å to each other, GiWat favors more templates, then less spread and lower backbone RMSD.

`candidates.csv` gives the reason for each final decision. `run.json` records input hashes, alignments, settings and rejection counts. The occupancy of 1.00 on chain W in `sites.pdb` is a placeholder. The coordinates alone cannot tell you how often a water occupies a site.

## Optional checks

**Hydrogen bonds.** With explicit target hydrogens, `--directional` tests 16,384 water orientations per site. A pose needs two simultaneous hydrogen bonds with donor–acceptor distance ≤3.5 Å, hydrogen–acceptor distance ≤2.5 Å and donor–hydrogen–acceptor angle ≥135°. See `orientations.json`.

**GDP pocket.** Use `--gdp-chain D` with an `alpha` chain, replacing D with the chain containing GDP. The ligand must have 28 heavy atoms with matching names in the target and templates. For waters within 3.5 Å of a GDP nitrogen or oxygen, GiWat compares a Gα P-loop fit (`--loop 40 48` by default) with a local backbone and GDP fit. `shift_A` measures the difference. These unrefined positions can overlap and appear only in `gdp_seeds.csv`.

For other options, run `python giwat.py predict --help`.

## 1OMW

The [README example](../README.md#try-it-on-1omw) withholds the target waters in memory. With the [reference files identified by these checksums](../examples/references.sha256), 69 transfers yielded 14 candidates and four sites.

| Site | 6CRK water | 1GP2 water | 1OMW match | Closest 1TBG match after local fitting |
|---|---|---|---|---|
| 1 | B474 | B415 | None | C397, 0.132 Å |
| 2 | B477 | B352 | B341, 0.346 Å | None |
| 3 | B506 | B402 | None | B416, 0.140 Å |
| 4 | B551 | B430 | None | B403, 0.302 Å |

[compare.py](../examples/compare.py) matches predicted and deposited oxygens one to one within 1 Å in the original 1OMW coordinates. Only site 2 matches. The other three have nearby waters in 1TBG after separate local fits. `checks.csv` reports each copy of the 1TBG β chain.

## Tests

Run from the repository root after `fetch`. Omit `GIWAT_DB=cache` for the synthetic tests alone.

```bash
GIWAT_DB=cache python -m unittest discover -s tests -v
```
