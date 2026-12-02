# Trajectory sources and evidence

| Case | Files and checks | Supported measurements |
| --- | --- | --- |
| Prepared 3PTB endpoints | Two GRO files, registered atom order, separate TPR for topology | Two structures, their distances and fitted differences |
| Bounded 3PTB execution | Original TPR, GROMACS log and checkpoint, one saved frame | Execution and output cadence |
| ProLIF 2.2.3 teaching excerpt | SHA-256-locked PDB and XTC, common coordinates, 250 checked frames | Per-segment contact occupancy, aligned RMSF, ligand motion and observed representatives |
| Generated controls | Known motions, verified GRO and binary readers, three seeded realizations | Geometry checks, frame subset comparisons and replica demonstrations |
| Adenylate kinase DIMS | Four hashed MDAnalysisTests 2.11.0 inputs, 3,341 mapped atoms, 98 observed frames, matched closed and open references | Geometry and fitted displacements along a biased transition path |
| Plattner trypsin archive | Record metadata and small archived header ranges inspected | Acquisition instructions; full-archive and topology checks pending |

The experimental 3PTB entry identifies the initial biological system. The prepared states and TPR come from a separate deposit. Source identity matters even for two data sets involving trypsin and benzamidine. [Experimental structure](https://www.rcsb.org/structure/3PTB) · [Registered prepared states](https://doi.org/10.5281/zenodo.17062773)

## Recorded ProLIF case

The bytes for `top.pdb` and `traj.xtc` are pinned to the same distribution. The source lock records the exact package member, length and digest of each. The feed contains 5,067 atoms and 250 frames. The PDB comparison, 5,139 covalent bonds per frame and continuous ligand geometry support this case’s atom mapping. Each contiguous segment has its own occupancy denominator. The viewer shows the clock labels and source-frame numbers separately. [ProLIF tutorial](https://prolif.readthedocs.io/en/stable/notebooks/md-ligand-protein.html) · [Source lock](../cases/prolif/source.json)

## Larger trypsin data set

The Plattner record contains two tar archives totalling over 18 GB. The source lock names one coordinate member in each. The acquisition tool verifies the entire archive against the deposit before copying a single regular member. Choose one archive for this check. A directory with sufficient free space and a complete download are prerequisites. [Original data and publications](https://zenodo.org/records/8249902) · [Archive sizes and checksums](../cases/trypsin-trajectories/source.json)

```bash
mkdir -p .cache/plattner
curl -fL --retry 3 "https://zenodo.org/records/8249902/files/gpugrid-trajs.tar?download=1" -o .cache/plattner/gpugrid-trajs.tar
python scripts/prepare_public_subset.py --archive .cache/plattner/gpugrid-trajs.tar --out runs/plattner-subset
```

The output receipt identifies the original member, archive and extracted-file hashes. Scientific analysis still needs the originating topology, corresponding reference coordinates and atom-order evidence for that specific filtered trajectory. Provide those files before registering or interpreting this subset.
