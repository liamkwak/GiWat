# GiWat

**Find internal hydration sites that recur across experimental G protein structures.** GiWat transfers water oxygens into a target structure by superposing the nearby protein backbone around each water. It compares the transferred positions and tests the resulting sites for polar contacts, clashes and access to bulk solvent.

The included reference set focuses on Gαᵢ₁β₁γ₂. Supply a PDB or mmCIF file of a related G protein, alone or in a larger complex. The output includes an oxygen overlay for molecular viewers and a table showing the evidence for each site.

## Quick start

Use Python 3.10 or later. The example uses a POSIX shell.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python giwat.py fetch --db cache
python giwat.py predict --target complex.pdb --chains alpha=A beta=B gamma=C \
    --db cache --out results
```

Replace `complex.pdb` and the chain identifiers with your own. Use the **author chain IDs** of the target. For a single subunit, specify just that chain, for example `--chains beta=B`. Use `_` for a blank chain. Only `fetch` needs a network connection. It downloads missing mmCIF files from the [RCSB PDB file service](https://www.rcsb.org/docs/programmatic-access/file-download-services) and prints their SHA-256 digests. Prediction runs locally.

Open `results/sites.pdb` together with the original target in the same coordinate frame. Site IDs refer to the predicted oxygens on chain W. The occupancy field of 1.00 is a PDB placeholder. Use a new output directory for each run.

## Reproduce a public example

Withhold every deposited water from [1OMW](https://www.rcsb.org/structure/1OMW), then predict sites on its Gβ₁ chain. Keep the other chains and ligands as obstacles. The reference water coordinates enter the comparison only after prediction.

```bash
python examples/compare.py cache/1OMW.cif --strip dry.cif
python giwat.py predict --target dry.cif --chains beta=B --db cache --out example-out
python examples/compare.py cache/1OMW.cif --sites example-out/sites.pdb
```

With the [recorded reference files](examples/references.sha256), 69 oxygen transfers yielded 14 consensus candidates and four shielded sites. The comparison matches predicted and deposited oxygens one to one within 1.0 Å. One prediction matched one of the 26 deposited waters in 1OMW. Three other sites had nearby waters in a separate check against [1TBG](https://www.rcsb.org/structure/1TBG).

| Site | 6CRK water | 1GP2 water | 1OMW match | Closest 1TBG match after local fitting |
|---|---|---|---|---|
| 1 | B474 | B415 | None | C397, 0.132 Å |
| 2 | B477 | B352 | B341, 0.346 Å | None |
| 3 | B506 | B402 | None | B416, 0.140 Å |
| 4 | B551 | B430 | None | B403, 0.302 Å |

This example measures geometric agreement for one target. A missing crystallographic water leaves occupancy unresolved. Agreement in another structure provides separate evidence and does not count toward the 1OMW recovery result.

## Inputs and options

Start with one compact, unwrapped complex before embedding it in a membrane or adding bulk solvent. Retain relevant interaction partners, cofactors and existing structural waters. The reader takes the first model, groups atoms by author residue number and insertion code, and prefers alternate A when available. It recognizes common CHARMM histidine and lipidated amino acid names.

| Option | Effect |
|---|---|
| `--directional` | Test 16,384 rigid water orientations per candidate and require at least two simultaneous hydrogen bonds. Supply explicit hydrogens on the target. |
| `--append-chain V` | Also write `hydrated.pdb` with oxygen markers on an unused chain. Requires a single-model PDB without MODEL or MASTER records. The input stays intact. |
| `--strip-waters` | Ignore existing target waters for a recovery test. By default they exclude overlapping predictions. |
| `--gdp-chain D` | Report individual GDP-pocket seed positions in a separate table. See the limitations below. |
| `--exclude-id 1ABC` | Omit a template or check entry when the source ID is missing from a prepared target. The target's own PDB ID is excluded automatically when present. |
| `--support 3` | Require support from at least three distinct template entries. Add eligible templates to the catalog first. |
| `--max-b 45` | Apply an optional template water B-factor ceiling in Å². No ceiling is imposed by default. |
| `--no-checks` | Skip the post-prediction comparison structures. |

Run `python giwat.py predict --help` for the remaining thresholds. If the target is a prepared complex with no PDB header, identify its source explicitly to avoid testing a structure against itself.

### GDP-bound Gαᵢ₁

```bash
python giwat.py predict --target protonated.pdb --chains alpha=A beta=B gamma=C \
    --directional --gdp-chain D --loop 40 48 --db cache --out gdp-results
```

The optional GDP screen transfers each positive-occupancy HOH oxygen within 3.5 Å of a GDP N or O atom. It uses a fit to Gα N, Cα and C atoms across the target P-loop (residues 40–48 by default). A second fit uses the local backbone and nearby GDP atoms within a 5 Å neighborhood. Interchangeable nonbridging phosphate oxygens are omitted from this second fit. `shift_A` reports the disagreement between fits.

Use a complete GDP with matching heavy-atom names in each α template and the target. Specify the chain that contains GDP, which may differ from the α chain. Raw seeds can overlap one another or the target and are kept out of `sites.pdb`. Merging, hydrogen placement, energy refinement and final acceptance of GDP waters require a separate procedure.

## Reference database

The local database consists of a chain catalog and cached experimental coordinates. The default [catalog](references.csv) is also embedded in `giwat.py` for standalone use.

| Entry | Role | Author chains |
|---|---|---|
| [6CRK](https://www.rcsb.org/structure/6CRK) | Template | α A, β B, γ G |
| [1GP2](https://www.rcsb.org/structure/1GP2) | Template | α A, β B, γ G |
| [1OMW](https://www.rcsb.org/structure/1OMW) | Check | β B, γ G |
| [1TBG](https://www.rcsb.org/structure/1TBG) | Check | β A, B, C and D in separate rows |

To extend the database, edit a copy of the CSV. Select experimentally resolved homologs appropriate to the subunit and nucleotide state. Confirm chain identities, mutations, modeled water content and local resolution. Use one row per template PDB entry. Repeated rows are permitted for check structures so that different copies can be inspected. Each check PDB appears at most once in a site's summary.

```bash
python giwat.py catalog > my-references.csv
# Edit my-references.csv before running these commands.
python giwat.py fetch --catalog my-references.csv --db my-cache
python giwat.py predict --catalog my-references.csv --db my-cache \
    --target complex.pdb --chains beta=B --out my-results
```

## How sites are selected

1. **Residue correspondence.** Globally align the observed Cα sequences of each specified subunit. Defaults require ≥75% identity across aligned pairs, ≥70% coverage of the shorter observed sequence and at least 15 residue pairs. Inspect the alignments when using distant homologs or large insertions.
2. **Reference waters.** Require full occupancy by default, more than 5 Å of clearance from nonselected partners and ligands, and a circular variance of at least 0.60 among the directions to protein heavy atoms within 10 Å. Require N or O contacts to at least two mapped residues within 3.5 Å. Reject substitutions at these polar contacts.
3. **Local fitting.** For each oxygen, calculate a proper least-squares rotation and translation using at least 15 corresponding N, Cα and C atom pairs within 10 Å in the source. Reject backbone RMSD above 1 Å. Each oxygen has its own transform.
4. **Consensus.** Require reciprocal nearest oxygens within 1 Å in at least two distinct template entries. All pairs in a group must agree. Transfer their unweighted centroid. At least two polar residue contacts must be shared by all members and the target. The target must pass the same circular variance test. Positions within 5 Å of GDP or a recognized guanine nucleotide are excluded.
5. **Steric and solvent checks.** Reject oxygen distances below 2.55 Å to N/O, 2.85 Å to other heavy atoms or 2.60 Å to an existing water. Flood the solute exterior using 26-connected grids. The nearest bulk-connected probe center must be more than 2 Å from the site in all three tests. Probe radii and grid spacings in Å are (1.2, 0.5), (1.4, 0.5) and (1.4, 0.4). Favor greater template support and then smaller spread and RMSD when candidate oxygens are closer than 2.60 Å.
6. **Optional directional test.** Infer N/O donor parents from same-residue covalent distances. Inspect water O–H poses with an O–H distance of 0.9572 Å and H–H distance of 1.5139 Å using a fixed random seed. Require donor–acceptor ≤3.5 Å, hydrogen–acceptor ≤2.5 Å and donor–hydrogen–acceptor ≥135°. Treat oxygen atoms and appropriate neutral histidine nitrogens as possible acceptors. Each water is screened separately.
7. **Independent checks.** Fit the target neighborhood of each accepted site into each applicable check chain and report the nearest observed water. This evidence cannot promote a rejected site or increase the primary template count.

The method screens a static model. Its output depends on protonation, local alignment, reference selection and grid discretization. It does not estimate equilibrium occupancy, residence time or binding free energy. Review proposed sites and optimize water geometry before MD.

## Output files

| File | Contents |
|---|---|
| `sites.pdb`, `sites.csv` | Accepted oxygen positions, source IDs, spread, fit quality, shared polar contacts and corroborating PDB entries |
| `transfers.csv` | Individual reference waters passing the local fit, occupancy and B factors |
| `candidates.csv` | Candidates passing the initial target checks, with final selection or rejection reasons |
| `checks.csv` | Per-copy fits to check structures and nearest-water distances |
| `run.json` | Input digests, chain correspondence statistics, filtering counts, options and software versions |
| `orientations.json` | Trial hydrogen coordinates, partners and angles with `--directional` |
| `gdp_seeds.csv` | Unrefined nucleotide-pocket observations with `--gdp-chain` |

All distances and RMSDs are in Å. Angles are in degrees. Support counts PDB entries, which can share experimental or modeling biases.

## Tests and attribution

```bash
python -m unittest discover -s tests -v
GIWAT_DB=cache python -m unittest discover -s tests -v
```

The first command uses synthetic structures. The second also tests the public example using the downloaded cache. The example was tested with Python 3.11.4, Biopython 1.89, NumPy 2.4.6 and SciPy 1.17.1.

GiWat is an independent implementation for G proteins inspired by the transfer of homologous waters described in [HomolWat, Nucleic Acids Research (2020)](https://doi.org/10.1093/nar/gkaa440). It does not call the HomolWat server. When reporting results, cite the experimental structures used and give the chain catalog, file digests, thresholds and any subsequent water refinement.
