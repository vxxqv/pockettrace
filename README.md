# PocketTrace

PocketTrace compares deposited protein structures and analyzes validated molecular trajectories. Explore fitted backbones, inspect the atom pairs behind pocket contacts, and download the measurements.

**[Open the structure atlas](web/atlas.html)** · [Compare your files](https://vxxqv.github.io/pockettrace/web/compare.html) · [Original workbench](web/index.html) · [Atlas methods](docs/structure-atlas.md) · [Release notes](release/v2.0.0.md)

The atlas includes **38 new comparisons across 19 protein systems** from 55 checksum-verified PDB deposits. Search by protein, ligand, or accession. Rotate the two fitted structures, select a residue, adjust the contact cutoff, and download a complete CSV. The atlas runs offline in a browser. To compare two of your own structures, open [Compare files](web/compare.html) in the local copy or use the link above. Your files are processed in the browser.

[![The PocketTrace structure atlas showing the adenylate kinase overlay and searchable case library](docs/images/structure-atlas.webp)](web/atlas.html)

Try [adenylate kinase with AP5](web/atlas.html#case=adk-ap5), [heme contacts in myoglobin](web/atlas.html#case=myoglobin-oxygen), or [the ubiquitin crystal and NMR comparison](web/atlas.html#case=ubiquitin-nmr). [Rebuild the atlas and verify its measurements](docs/structure-atlas.md#rebuild-and-verify)

## Original workbench and reports

In the 3PTB trypsin–benzamidine case, Ser195 crosses the 0.40 nm heavy-atom cutoff. Its closest distance is 0.4569 nm initially and 0.3791 nm finally. Ten contacts persist and none are lost.

[Explore the tools](docs/workbench.md) · [Reproduce the analyses](docs/reproduce.md) · [Read the methods](docs/methods.md)

[![PocketTrace showing the two measured structures and the contact change at Ser195](docs/images/workbench.webp)](web/index.html)

| Source | Explore | Standalone report and data |
| --- | --- | --- |
| Two deposited bovine trypsin–benzamidine endpoints | Rotate the structures, select an atom pair, change the contact cutoff, compare fits and trace a polar contact through a specific water oxygen. | [Endpoint report](examples/3ptb/report.html) · [Geometry and receipts](web/downloads/3ptb-endpoints.zip) |
| ProLIF ligand–receptor teaching trajectory | Replay 250 recorded frames. Inspect residue occupancy, fitted pose and fluctuation, representative frames and within-segment contact coupling. | [Trajectory report](examples/public-trajectory/report.html) · [Frame and residue tables](web/downloads/public-trajectory.zip) |
| Adenylate kinase closed-to-open DIMS transition | Select one of 98 recorded conformations. Inspect three protein domains and the independently fitted distances to two structural references. | [Enzyme report](examples/adk/report.html) · [Domain measurements](web/downloads/domain-motion.zip) |
| Generated controls and a bounded GROMACS run | Compare known shifts, rigid transformations, box crossings and frame subsets. Inspect the output of the 250-step execution. | [Generated series](examples/trajectory/report.html) · [Execution receipt](examples/smoke/report.html) |

Start at **Structure → Atom ruler** to see why following a fixed ligand atom gives a different starting distance than following the closest atom in each state. In **Recorded trajectory → Representative frames**, select a representative to open the original saved frame. Under **Enzyme motion**, move to frame 97 to see the reference fits at the open end of the transition.

## Reproduce the endpoint measurements

Use Python 3.12 or newer. The core installation includes NumPy and Matplotlib. The first fetch retrieves about 4.8 MB from the public deposit and verifies the original checksums and local SHA-256 values. Later runs use the verified local files.

```bash
python -m pip install -e .
pockettrace doctor
pockettrace fetch --out .cache/3ptb
pockettrace endpoints --case cases/3ptb --inputs .cache/3ptb --out runs/3ptb-endpoints
```

Open `runs/3ptb-endpoints/report.html` in your browser. Start with the gained and lost contacts, inspect the fitted overlay and download the complete residue table or atom-mapping receipt. The report embeds its figure and downloads and works offline.

With its dependencies installed, the clean-install check took 9.7 seconds to fetch the two original files and 2.5 seconds to compute the report. To continue in a molecular viewer, open the two-model mmCIF from the [aligned coordinate bundle](web/downloads/aligned-pocket-mmcif.zip). Each model has 156 heavy atoms with an explicit source-serial mapping. [Execution record](release/checks.json)

## What was compared

The program maps 35,056 atom identities between two prepared structures, fits the final protein onto the initial protein using 223 Cα atoms, and carries that transformation onto the nine benzamidine heavy atoms. Contact distances use the minimum periodic image before fitting. The two deposited structures support endpoint displacement and contacts. Time-resolved metrics need a validated frame series.

[Experimental structure](https://www.rcsb.org/structure/3PTB) · [Prepared coordinates by Vervust et al.](https://doi.org/10.5281/zenodo.17062773)

## Run the recorded trajectories

Install the trajectory extra once. Each analysis verifies the original source files and writes a new output directory.

```bash
python -m pip install -e '.[trajectory]'
pockettrace tutorial --inputs .cache/prolif --out runs/tutorial
python scripts/verify_public_trajectory.py --source cases/prolif/source.json --inputs .cache/prolif --run runs/tutorial --out runs/tutorial-check.json
python scripts/export_public_series.py --run runs/tutorial --independent runs/tutorial-check.json --out runs/tutorial-site
pockettrace domains --inputs .cache/adk --out runs/domain-motion
python scripts/export_domains.py --run runs/domain-motion --out runs/domain-site
python scripts/adk_contact_map.py --inputs .cache/adk --run runs/domain-motion --out runs/domain-contacts
```

Open `runs/tutorial-site/report.html` for the three continuous ProLIF segments and `runs/domain-site/report.html` for the biased enzyme transition. Each report includes units, exact observations and a verification receipt. [Data sources](DATA_SOURCES.md) · [Original v0.1.0 release record](release/v0.1.0.md)
