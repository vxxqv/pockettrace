# PocketTrace

Which protein residues change contact with a ligand between two deposited structures? In the 3PTB trypsin–benzamidine case, Ser195 crosses the 0.40 nm heavy-atom cutoff. Its closest distance is 0.4569 nm initially and 0.3791 nm finally. Ten contacts persist and none are lost.

## Try the endpoint case

Use Python 3.12 or newer. The core installation includes NumPy and Matplotlib. The first fetch retrieves about 4.8 MB from the public deposit and verifies the original checksums and local SHA-256 values. Later runs use the verified local files.

```bash
python -m pip install -e .
pockettrace doctor
pockettrace fetch --out .cache/3ptb
pockettrace endpoints --case cases/3ptb --inputs .cache/3ptb --out runs/3ptb-endpoints
```

Open `runs/3ptb-endpoints/report.html` in your browser. Start with the gained and lost contacts, inspect the fitted overlay and download the complete residue table or atom-mapping receipt. The report embeds its figure and downloads and works offline.

## What was compared

The program maps 35,056 atom identities between two prepared structures, fits the final protein onto the initial protein using 223 Cα atoms, and carries that transformation onto the nine benzamidine heavy atoms. Contact distances use the minimum periodic image before fitting. The two deposited structures support endpoint displacement and contacts. Time-resolved metrics need a validated frame series.

[Experimental structure](https://www.rcsb.org/structure/3PTB) · [Prepared coordinates by Vervust et al.](https://doi.org/10.5281/zenodo.17062773)
