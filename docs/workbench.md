# Use the structural workbench

Open [the workbench](../web/index.html) from the extracted project folder. Case data, graphics and downloads come with the site. Select a case at the top, then a measurement inside that case.

## Trace a contact to its atoms

1. On **Structure → Contact ledger**, select **Gained**. The two-endpoint comparison returns Ser195 at the inclusive 0.40 nm cutoff.
2. Open **Atom ruler**. Holding the Ser195 oxygen and ligand C6 fixed gives 0.48142 nm initially and 0.37910 nm finally. Selecting C5 gives a different initial minimum. The closest atom can change between structures.
3. Open **Pocket waters** to inspect an oxygen identity and both distances connecting the protein and ligand through it. Each path belongs to one deposited structure.
4. Use **Endpoint files** to download the complete coordinates used for the replay, distance table and independent calculations. The original Zenodo files can be fetched separately. [Endpoint report](../examples/3ptb/report.html)

## Follow the recorded ligand

Select **Recorded trajectory**. Its three segments have 84, 83 and 83 frames. Switch segments before comparing any time-dependent quantity.

| Question | Tool |
| --- | --- |
| Which conformation represents a contact cluster? | **Representative frames** lists observed medoids. Its button opens the original saved frame. |
| How often was a particular contact observed? | **Contact raster** uses a selectable geometric cutoff and retains the frame count behind each fraction. |
| Does an observation depend on the saved frames retained? | **Window stability** varies the window, stride and block length. Export the selected frame indices and measured distances. |
| Do two contacts occur together or with a lag? | **Contact coupling** counts all four joint outcomes within one continuous segment. Inspect the denominator and the number of eligible frame pairs. |
| How does ligand pose change alongside the protein? | **Pose & fluctuation** shows fitted ligand projections and per-residue Cα RMSF from the same segment. |

## Compare conformations of an enzyme

**Contact episodes** traces uninterrupted strings of saved frames for a chosen residue and cutoff in the recorded ligand trajectory. Choose a segment and download the first and last inclusive source frame, counting each run's boundary censoring separately. It can identify an interrupted contact or an all-segment contact. The length is a count of saved observations. [Open contact episodes](../web/index.html#episodes)

[![Adenylate kinase domain geometry and its matched backbone displacement measurements](images/domains.webp)](../web/index.html#domains)

- **Domain opening** shows the angle and distances of the CORE, LID and NMP centroids for one selected frame.
- **Reference landscape** plots the two independently fitted backbone RMSDs to the closed and open PDB structures.
- **Distance-change map** bins all 22,155 nonlocal Cα pairs. Filter by a domain pair and inspect individual measurements behind the colors.
- **Reference contacts** tracks the first and last recorded frames separately. Each fraction has a measured numerator and a fixed reference denominator. [Enzyme report](../examples/adk/report.html) · [All nonlocal pair measurements](../web/downloads/domain-contact-map.zip)

## Learn with controlled frames

**Fixture series** contains stationary, rigid, intermittent, box-crossing, outside and threshold examples with known geometry. **Replicas** compares three independently seeded examples on a common grid. **Evidence** lets you verify a local file against a selected receipt. [Methods and definitions](methods.md) · [Case origins](trajectory-provenance.md)
