# Test fixtures

Tiny **real excerpts** of the public datasets, so the data pipeline is tested offline and fast.
Rows were chosen to cover each real-world edge case the pipeline must handle; the expected
counts are asserted in `tests/test_data_loaders.py`, so change fixtures and tests together.

| File | Excerpt of | Rows | Edge cases included |
|---|---|---|---|
| `clintox_tiny.csv.gz` | MoleculeNet ClinTox (`clintox.csv.gz`, from Gayvert et al., Cell Chem. Biol. 2016) | 29 | approved, toxic-failure and both-flag rows; salts; a `*` atom; an unparsable SMILES; inorganics; two duplicate pairs whose labels disagree |
| `approved_tiny.json` | ChEMBL_37 approved (max_phase 4) small molecules, in the `fetch_chembl_approved` snapshot format | 21 | withdrawn drugs; a molecule with no structure; an inorganic; two parent/salt pairs with different `first_approval` |
| `metabolites_tiny.tsv` | Human-GEM v2.1.1 `model/metabolites.tsv` (full columns) | 59 (23 metabolites x compartments) | charged forms; empty SMILES; `*` generic metabolites; two ids with the same structure |
| `neuro_drd2_activities_tiny.json` | ChEMBL_37 binding activities (`Ki`/`Kd`/`IC50`, pChEMBL set) of human DRD2 (CHEMBL217), in the `fetch_chembl_activities` snapshot format | 97 records, 66 molecules | six drugs (haloperidol, clozapine, olanzapine, dopamine, risperidone, aripiprazole) with several disagreeing measurements each; 60 single-measurement molecules from across the full listing (22 below pChEMBL 6, 38 above); 7 records ChEMBL flags as potential duplicates |
| `uniprot_P14416_tiny.json` | UniProt P14416 (DRD2_HUMAN), in the `fetch_uniprot_record` snapshot format | full 443-residue sequence | four "Binding site" residues (114, 193, 197, 393; ligand dopamine; PDB 8TZQ, 8U02) |
| `uniprot_P28223_tiny.json` | UniProt P28223 (5HT2A_HUMAN) | full 471-residue sequence | two "Binding site" residues (155, 343; ligand serotonin) |

The measurement failure modes ChEMBL's own filters normally remove (a `>` relation, a rat target,
a validity comment, ...) are tested by editing a copy of a real record in `tests/test_neuro.py`.

Sources and licenses: ChEMBL is CC BY-SA 3.0 (EMBL-EBI); Human-GEM is CC BY 4.0
(SysBioChalmers/Human-GEM); UniProt is CC BY 4.0. Keep fixtures under a few tens of kB.
