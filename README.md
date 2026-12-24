# GiWat

GiWat predicts buried water sites in G proteins. It aligns the backbone around each reference water to your structure. The two default Gαᵢ₁β₁γ₂ templates, [6CRK](https://www.rcsb.org/structure/6CRK) and [1GP2](https://www.rcsb.org/structure/1GP2), must agree on the oxygen position to within 1 Å.

## Try it on 1OMW

GiWat requires Python 3.10 or later. Run `fetch` once to download the four reference structures from the RCSB PDB.

```bash
git clone https://github.com/liamkwak/GiWat.git
cd GiWat
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python giwat.py fetch

python giwat.py predict --target cache/1OMW.cif --chains beta=B \
    --strip-waters --out example-out
python examples/compare.py cache/1OMW.cif --sites example-out/sites.pdb
```

`--strip-waters` hides all 26 waters in [1OMW](https://www.rcsb.org/structure/1OMW) during prediction. Of the [four sites GiWat predicts on Gβ₁](docs/methods.md#1omw), only site 2 matches a deposited water within 1 Å. It lies 0.346 Å from B341.

## Use your own structure

```bash
python giwat.py predict --target complex.pdb --chains alpha=A beta=B gamma=C --out results
```

Replace `complex.pdb` with your PDB or mmCIF file and use its author chain IDs. For Gβ alone, use `--chains beta=B` if B is the β chain. Choose a new output directory for each run.

Open `results/sites.pdb` alongside the target to see the predicted oxygen positions. `results/sites.csv` lists the source waters and nearby residues for each site.

See [site selection and optional checks](docs/methods.md) or run `python giwat.py predict --help`.

GiWat is an independent implementation for G proteins inspired by the transfer of homologous waters described in [HomolWat, Nucleic Acids Research (2020)](https://doi.org/10.1093/nar/gkaa440).
