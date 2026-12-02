# Reproduce PocketTrace

Run from a clean checkout with Python 3.12 or newer. Use a new output path for each command that creates results. The core package includes the 3PTB source and selection records. The trajectory extra includes MDAnalysis.

```bash
python -m venv .venv
# Linux or macOS
. .venv/bin/activate
# Windows PowerShell uses .\.venv\Scripts\Activate.ps1
python -m pip install '.[trajectory]' 'jsonschema==4.26.0'
pockettrace doctor
python -m unittest discover -s tests -v
```

## Two deposited structures

```bash
pockettrace fetch --out .cache/3ptb --with-tpr
pockettrace endpoints --inputs .cache/3ptb --out runs/3ptb
pockettrace inspect --inputs .cache/3ptb --with-topology --out runs/3ptb-replay
pockettrace distance --replay runs/3ptb-replay/replay.json --atoms 2541 3236
python scripts/verify_internal_geometry.py --case cases/3ptb --inputs .cache/3ptb --run runs/3ptb-replay --out runs/geometry.json
python scripts/verify_hydrogen_bonds.py --case cases/3ptb --inputs .cache/3ptb --run runs/3ptb-replay --out runs/hydrogen.json
python scripts/verify_water_paths.py --case cases/3ptb --inputs .cache/3ptb --run runs/3ptb-replay --out runs/waters.json
```

Open `runs/3ptb/report.html`. The atom ruler measures the same oxygen–carbon pair in both endpoints. The changed contact table also reports the minimum over all candidate heavy atoms, which can select a different carbon.

## Recorded trajectory

```bash
pockettrace tutorial --inputs .cache/prolif --out runs/tutorial
python scripts/verify_public_trajectory.py --source cases/prolif/source.json --inputs .cache/prolif --run runs/tutorial --out runs/tutorial-independent.json
python scripts/export_public_series.py --run runs/tutorial --independent runs/tutorial-independent.json --out runs/tutorial-site
```

Open `runs/tutorial-site/report.html`. The ZIP contains the two measured TSVs, source record, all saved distances, independent check and the scientific definition. The binary trajectory stays in the local cache. Source frame 84 begins the second segment and frame 167 begins the third. The reported time values are the original XTC labels.

## Recorded enzyme transition

The case has two structural references and 98 frames. The first invocation fetches the locked MDAnalysisTests source archive (59,555,441 bytes) and extracts four verified files. An existing copy of that exact archive can be supplied with `--archive PATH`.

```bash
pockettrace domains --inputs .cache/adk --out runs/domains
python scripts/export_domains.py --run runs/domains --out runs/domain-site
python scripts/adk_contact_map.py --inputs .cache/adk --run runs/domains --out runs/domain-contacts
```

Open `runs/domain-site/report.html`. The TSV gives each frame index, domain RMSD, reference RMSD, center distance and opening angle. The JSON records numerical differences against the independent calculations. [Four original input digests](../cases/adk/source.json)

## Generated frames and subsets

```bash
python scripts/make_series.py --variant intermittent --with-xtc --out runs/generated
pockettrace analyze --manifest runs/generated/series.json --out runs/generated-full
pockettrace analyze --manifest runs/generated/binary-series.json --start 0 --stop 5 --stride 2 --out runs/generated-stride
```

The second command uses GRO frames and the third uses XTC frames 0, 2 and 4. Inspect `qc.json`, `frames.tsv`, `residues.tsv` and the HTML report. Run `pockettrace register --help` for a local binary trajectory. The registration needs a related topology, matching coordinates, explicit atom-order provenance and a source description.

## GROMACS and rebuilding the endpoint website data

Set up GROMACS 2026.3 on your search path, then run the following from the checkout. The bounded check uses the original TPR input and restricts step count, wall time and CPU threads. Its report records the real output cadence. The full casebook rebuild executes the endpoint analysis, independent geometry checks, six generated cases, three seeded replicas and actual binary-reader checks.

```bash
pockettrace smoke --inputs .cache/3ptb --gmx gmx --steps 250 --timeout 120 --threads 2 --out runs/smoke
python scripts/build_demo.py --inputs .cache/3ptb --gmx gmx --out runs/rebuilt-casebook
```

The first command produced one saved coordinate frame in the reference run. Read its log and checkpoint in the smoke receipt. The endpoint archive in `runs/rebuilt-casebook/web-data` also includes numerical agreement against independent tools.

### Open the aligned coordinates in another viewer

```bash
python scripts/export_mmcif.py --replay runs/rebuilt-casebook/replay --out runs/coordinate-exchange
python -m pip install gemmi==0.7.5
python tests/verify_mmcif.py --replay runs/rebuilt-casebook/replay/replay.json --export runs/coordinate-exchange --out runs/coordinate-roundtrip.json
```

Open `pocket-endpoints.cif` from the export. Model 1 is initial and model 2 is final after the registered protein fit. mmCIF lengths are angstroms. The companion TSV identifies the original deposition serial, source residue and atom name for each model atom. [wwPDB format guide](https://mmcif.wwpdb.org/docs/user-guide/guide.html)

## Browser and archive checks

Open [the workbench](../web/index.html) directly from the checkout. Its scripts, drawing code, case data and downloads are local. A headless browser can verify the measured interactions, downloads and responsive views.

```bash
python -m pip install playwright==1.65.2
python -m playwright install chromium
python tests/browser_workbench.py
python tests/check_accessibility.py --fetch-axe --width 390 --width 1366 --out accessibility.json
python scripts/verify_release.py
```

An independent, larger trypsin archive needs a separate multi-gigabyte download and a verified matching topology. Its acquisition command and evidence status appear in the [trajectory source guide](trajectory-provenance.md).
