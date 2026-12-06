# Test fixtures

Tiny **real excerpts** of the public datasets, so the data pipeline is tested offline and fast.
Rows were chosen to cover each real-world edge case the pipeline must handle; the expected
counts are asserted in `tests/test_data_loaders.py`, so change fixtures and tests together.

| File | Excerpt of | Rows | Edge cases included |
|---|---|---|---|
| `clintox_tiny.csv.gz` | MoleculeNet ClinTox (`clintox.csv.gz`, from Gayvert et al., Cell Chem. Biol. 2016) | 29 | approved, toxic-failure and both-flag rows; salts; a `*` atom; an unparsable SMILES; inorganics; two duplicate pairs whose labels disagree |
| `approved_tiny.json` | ChEMBL_37 approved (max_phase 4) small molecules, in the `fetch_chembl_approved` snapshot format | 21 | withdrawn drugs; a molecule with no structure; an inorganic; two parent/salt pairs with different `first_approval` |
| `metabolites_tiny.tsv` | Human-GEM v2.1.1 `model/metabolites.tsv` (full columns) | 59 (23 metabolites x compartments) | charged forms; empty SMILES; `*` generic metabolites; two ids with the same structure |

Sources and licenses: ChEMBL is CC BY-SA 3.0 (EMBL-EBI); Human-GEM is CC BY 4.0
(SysBioChalmers/Human-GEM). Keep fixtures under a few tens of kB.
