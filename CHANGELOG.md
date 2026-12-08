# Changelog

## 2.0.1

- Compare your own PDB and mmCIF files in the atlas. Choose chains, align Cα backbones by sequence or residue IDs, inspect the overlay, and export paired residue measurements. The comparison runs locally in the browser.
- Load selected structure files when the comparison page finishes starting, even if the files were chosen early.

## 2.0.0

- Explore 38 new structural comparisons across 19 protein systems from 55 pinned PDB deposits.
- Search by name, accession or ligand and filter by protein group or measurement type. Open a case directly from a link.
- Rotate the fitted backbones, inspect displacement by residue, change the contact cutoff, and download an unfiltered CSV with atom identities.
- Rebuild the offline atlas from its source manifest and reproduce 38 independent RMSD checks and 8,926 heavy-atom contact checks. [Release verification](release/v2.0.0.md)

## 0.1.0

- Fit a registered 98-frame adenylate kinase transition against closed and open references. Replay domain opening and inspect 392 independently checked backbone and domain RMSDs.
- Inspect a map of 22,155 enzyme residue pairs and both reference-contact curves. Export aligned endpoint pocket models in mmCIF and trace each coordinate through its source serial.

- Compare the registered 3PTB endpoints with mapped atoms, periodic residue contacts, pocket alignment and an independently checked gained/lost table.
- Inspect ligand angles and torsions, hydrogen-bond geometry, two-leg water paths and cutoff-dependent contacts.
- Follow real stored frames from the public ProLIF teaching trajectory. Explore per-segment RMSF, ligand PCA, contact occupancy, source-frame representatives and window sensitivity.
- Validate generated positive and negative controls, binary trajectory inputs and compatible replica summaries. Emit separate evidence for bounded GROMACS runs.
- Open the offline website, standalone example reports and downloadable numerical receipts. [Release verification](release/v0.1.0.md)
