# Structure atlas

The atlas contains **38 comparisons across 19 protein systems**, measured from **55 public Protein Data Bank deposits**. There are 13 backbone comparisons, 16 cases with one selected ligand, and nine cases with the same ligand code selected in both structures. [Open the atlas](../web/atlas.html) · [Source manifest](../cases/atlas/manifest.json)

## Try four comparisons

| Example | What to inspect |
| --- | --- |
| [Adenylate kinase with AP5](../web/atlas.html#case=adk-ap5) | Compare the open and bound backbones. The fit uses 214 Cα atoms and has an RMSD of 0.713 nm. Only the comparison structure has a selected pocket. |
| [Phosphoglycerate kinase with 3-phosphoglycerate](../web/atlas.html#case=pgk-closed) | Compare 3PG contacts in the open and closed references. Move the cutoff and filter to gained or lost contacts. |
| [Myoglobin with and without oxygen](../web/atlas.html#case=myoglobin-oxygen) | Inspect the heme pockets at a backbone RMSD of about 0.015 nm. The measured contact distances are to heme. |
| [Ubiquitin X-ray and NMR model](../web/atlas.html#case=ubiquitin-nmr) | Compare the first NMR model with a crystal structure. The workbench displays the experimental method for each. |

Filter by protein name, PDB accession, ligand code, group, or measurement type. Select a residue in the table, displacement plot, or overlay to see the same position highlighted. The tabular view exposes both distances and the atom names behind each minimum. The case fragment in the address bar keeps a chosen comparison shareable. The CSV includes every matched residue, the two accessions and chains, and the active cutoff. Blank distances mark sides without a selected ligand.

## Compare your own structures

1. Open [Compare files](../web/compare.html) from the atlas. Choose two uncompressed PDB or PDBx/mmCIF coordinate files up to 24 MiB each.
2. Select the reference and comparison chains. PocketTrace reads the first coordinate model and initially selects the longest observed chain in each file.
3. Choose **Sequence alignment** when residue numbering differs or **Residue IDs** when the files share numbering. Sequence mode globally aligns the observed amino-acid positions with a match score of +3 and mismatch and gap scores of −2. ID mode pairs residue numbers and insertion codes. mmCIF inputs can fall back to label numbering when author numbers are unavailable.
4. Select **Compare structures**. Rotate the fitted Cα traces and use the plot or table to inspect a pair of residues. The CSV includes each filename, chain, author or label residue ID, and displacement in nanometers.

The fit uses identical amino-acid positions and requires at least three non-collinear pairs. The result shows both the matched count and each chain's observed Cα coverage. Residue ID pairing remains available for chains that exceed the sequence alignment's five-million-cell limit. At each position the reader selects the Cα conformer with the highest occupancy, breaking ties by alternate label. [PDB coordinate format](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html) · [PDBx/mmCIF atom_site fields](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/atom_site.html)

The comparison page runs offline and keeps coordinates in browser memory. **Clear files** drops the inputs and result. CSV downloads are saved by the browser.

## How the comparisons are measured

- Each case chooses author chains and, when applicable, an explicit chemical component, chain, and residue number. Each source record pins the original file length and SHA-256. The workbench links to the deposited model and the paper where the original record provides a DOI. [wwPDB data policy](https://www.wwpdb.org/about/usage-policies)
- The reader takes the first coordinate model and keeps shared atoms plus one alternate conformer per residue. It chooses the alternate with the highest mean occupancy, breaking ties by alternate label. Zero-occupancy atoms and hydrogens are excluded from contact measurements.
- Cα atoms match by author residue number, insertion code, and amino-acid identity. Cases require 40 matched residues and at least 90% coverage of the observed Cα atoms on each chain. Conflicting identities stop the build. The fitted comparison backbone uses a proper rotation, and its ligand display coordinates receive the same transformation.
- Each contact distance is the minimum between the observed heavy atoms of a matched residue and the selected ligand in that deposit. The paired state labels use an inclusive cutoff, initially 0.40 nm. The title and chain in each source card establish the scope of a measurement. The atlas uses deposited coordinates for the selected chain and ligand. Other structural neighbors are described by their deposit records.
- Treat the atlas as a comparison of structural snapshots. The source labels help interpret differences in ligands, experimental methods and crystal environments. Use the [recorded trajectory views](../web/index.html#recorded) for measurements across saved frames.

## Rebuild and verify

From a source checkout with Python 3.12 or later:

```bash
python -m pip install -e '.[trajectory]'
python scripts/build_structure_atlas.py --fetch --check
python scripts/verify_structure_atlas.py --out atlas-verification.json
```

The rebuild fetches missing coordinate files into `.cache/atlas`, checks the source lock, and compares the regenerated browser data byte for byte. Subsequent runs can omit `--fetch`. To intentionally regenerate the checked-in browser data after adding verified cases, omit `--check`. The verifier uses MDAnalysis QCP for backbone RMSDs and SciPy to recompute the closest heavy-atom distances with the same registered atom selections. The release receipt records both the numeric results and the verified input digests. [Observed atlas verification](../release/atlas-verification.json)
