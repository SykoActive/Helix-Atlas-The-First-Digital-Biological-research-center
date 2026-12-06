# Helix Atlas research workflows

Extract all files into one directory. Run `node workflow.mjs` in Node.js 22 or later. The JavaScript calculations use bundled reference data and deterministic inputs. The simulation results describe computational hypotheses. Each method documents its domain.

## Fold and dock

`computeFold({target:'CA2',mode:'consensus'})` runs comparative modeling. Use `detail:'coordinates'` for the trace and the modeled zinc pocket. `computeDock({target:'CA2',mode:'consensus',ligand:'acetazolamide',seed:17,samples:400})` generates poses on that receptor. Both functions are exported by `discovery.mjs`. Their receptor signatures identify matching coordinates. `compareDockingRuns({runs:[...]})` replays two to four configurations and compares their best poses.

The input sequences are human CA I and CA II from the UniProt Consortium under CC BY 4.0. The two homolog templates, held-out target structures, and ideal ligand conformers come from the wwPDB archive. The assigned Cα trace and transferred pocket contain incomplete side chains at substitutions. The docking score estimates steric and metal-coordination geometry. Each result includes its source records and the scope of the calculation. [CA I](https://www.uniprot.org/uniprotkb/P00915/entry), [CA II](https://www.uniprot.org/uniprotkb/P00918/entry), [CA XIII template](https://www.rcsb.org/structure/3D0N), [CA VII template](https://www.rcsb.org/structure/3MDZ), [acetazolamide](https://www.rcsb.org/ligand/AZM), [brinzolamide](https://www.rcsb.org/ligand/BZ1).

| Module | Research data or method |
| --- | --- |
| molecular.mjs | Human ubiquitin [1UBQ](https://www.rcsb.org/structure/1UBQ), sequence composition, Gaussian network fluctuations and dimensionless overdamped relaxation. |
| complexes.mjs | Heavy-atom contact distances for p53–DNA [1TUP](https://www.rcsb.org/structure/1TUP) and U1A–RNA [1URN](https://www.rcsb.org/structure/1URN). |
| complexes.mjs, predictedStructure | Human α-globin [AF-P69905-F1](https://alphafold.ebi.ac.uk/entry/P69905), model v6. Helix Atlas extracts Cα coordinates and per-residue confidence. AlphaFold Protein Structure Database, Google DeepMind and EMBL-EBI. Distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [Jumper et al.](https://doi.org/10.1038/s41586-021-03819-2) and [Varadi et al.](https://doi.org/10.1093/nar/gkab1061). |
| rna.mjs | Nussinov-style noncrossing maximum-pair prediction on four short teaching sequences. [Nussinov and Jacobson](https://doi.org/10.1073/pnas.77.11.6309). |
| poses.mjs, poses-model.mjs | Local rigid redocking on human carbonic anhydrase II with acetazolamide [3HS4](https://www.rcsb.org/structure/3HS4). The neural model estimates pose error for simulated displacements of this same experimental pose. Retained ligand atom naming fixes the RMSD correspondence. |
| poses-train.py | Rebuild the fixed-system network using Python and NumPy. The file includes split seeds, hyperparameters and validation metrics. |
| ligand-comparison.mjs | Compare the bound ligand and zinc geometries from [3HS4](https://www.rcsb.org/structure/3HS4) and [4M2R](https://www.rcsb.org/structure/4M2R). |
| chemistry.mjs | Reference graph descriptors, neutral-record conversion, a held-out ordinary least squares boiling-point model, and mass-guided generation in the C1–C10 1-alcohol series. The ten normal boiling temperatures come from section 9.3 of the U.S. Coast Guard CHRIS data sheets. Each record links to its source sheet. [USCG ethanol sheet](https://cameochemicals.noaa.gov/chris/EAL.pdf). |

`complexes-prepare.mjs` rebuilds the experimental interface and AlphaFold snapshots from the three indicated PDB coordinate files. The resulting module records the SHA-256 digest of each original file.

Inputs and results can be exported from the workbench. The browser notebook persists in the current browser profile when browser storage is available. Export its JSON to keep a durable copy.

