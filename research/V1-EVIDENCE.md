# V1 evidence | Step 6 review

[Current status](README.md) · [Stage 000](stages/000-scope.md) · [Step 6 report](../results/step6_boltz2/summary.md)

This inventory shows what the two earlier runs recorded and used. V2 feature selection remains open.

## Review method

At the [reference commit](https://github.com/omidiz/molecule/tree/1695d0473fea43c73a35a630cf8ac81695bbcea0), we matched the `options.columns` list in each target's run file to the layer and feature names in `layers[].features[]` in its saved formula. Inclusion means membership in that final formula. A comparator may use a different number of columns.

| Target | Column list | Final formula | Evaluation report |
|---|---|---|---|
| DRD2 | [run.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-drd2/run.json) | [formula.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-drd2/formula.json) | [benchmark.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-drd2/benchmark.json) |
| 5-HT2A | [run.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-5ht2a/run.json) | [formula.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-5ht2a/formula.json) | [benchmark.json](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/results/step6_boltz2/neuro-5ht2a/benchmark.json) |

Both runs included 17 of 24 chemistry columns, 10 of 13 physics columns and all six biological outputs in the final formula. Identical membership does not establish identical parameters or complete data for every row.

- **Included** means the feature appears among the 33 members of both saved formulas. Membership says nothing about importance.
- **Constant** means `meta.fit.dropped_features` recorded a constant value across training rows as the reason for exclusion. Other datasets may differ.
- **No default function** means the name matched none of the [patterns defined in that revision](https://github.com/omidiz/molecule/blob/1695d0473fea43c73a35a630cf8ac81695bbcea0/src/molcompat/formula/spec.py). Its absence provides no evidence about the feature's information value.

## Column inventory

### Chemistry

| No. | Full column name | Description | Status in both formulas |
|---|---|---|---|
| 1 | `chemistry.mw` | Molecular weight | Included |
| 2 | `chemistry.clogp` | Calculated lipophilicity | Included |
| 3 | `chemistry.tpsa` | Topological polar surface area | Included |
| 4 | `chemistry.hbd` | Hydrogen bond donor count | Included |
| 5 | `chemistry.hba` | Hydrogen bond acceptor count | Included |
| 6 | `chemistry.rotatable_bonds` | Rotatable bond count | Included |
| 7 | `chemistry.heavy_atoms` | Non-hydrogen atom count | No default function |
| 8 | `chemistry.formal_charge` | Total formal charge | Constant |
| 9 | `chemistry.rings` | Ring count | Included |
| 10 | `chemistry.aromatic_rings` | Aromatic ring count | Included |
| 11 | `chemistry.fsp3` | Fraction of sp³-hybridized carbon atoms | Included |
| 12 | `chemistry.stereocenters` | Stereocenter count | Included |
| 13 | `chemistry.lipinski_violations` | Number of Lipinski rule violations | Included |
| 14 | `chemistry.qed` | Composite drug-likeness score | Included |
| 15 | `chemistry.cns_mpo_clogp` | Lipophilicity term in the CNS score | No default function |
| 16 | `chemistry.cns_mpo_mw` | Molecular weight term in the CNS score | No default function |
| 17 | `chemistry.cns_mpo_tpsa` | Polar surface area term in the CNS score | No default function |
| 18 | `chemistry.cns_mpo_hbd` | Hydrogen bond donor term in the CNS score | No default function |
| 19 | `chemistry.cns_mpo4` | Sum of four CNS score components | Included |
| 20 | `chemistry.n_alerts_pains` | Count of pan-assay interference alerts | Constant |
| 21 | `chemistry.n_alerts_brenk` | Count of Brenk structural alerts | Included |
| 22 | `chemistry.n_alerts_nih` | Count of NIH structural alerts | Included |
| 23 | `chemistry.metabolite_max_sim` | Maximum similarity to a reference metabolite | Included |
| 24 | `chemistry.metabolite_top5_mean_sim` | Mean similarity to the five closest metabolites | Included |

### Physics

| No. | Full column name | Description | Status in both formulas |
|---|---|---|---|
| 25 | `physics.rdkit_strain_n_conformers` | Number of distinct converged conformers | Included |
| 26 | `physics.rdkit_strain_converged_fraction` | Fraction of conformers that converged | No default function |
| 27 | `physics.rdkit_strain_median_kcal` | Median strain energy relative to the minimum | Included |
| 28 | `physics.rdkit_strain_max_kcal` | Maximum strain energy relative to the minimum | Included |
| 29 | `physics.rdkit_strain_rgyr_angstrom` | Radius of gyration | Included |
| 30 | `physics.rdkit_strain_npr1` | First normalized principal moment of inertia ratio | Included |
| 31 | `physics.rdkit_strain_npr2` | Second normalized principal moment of inertia ratio | Included |
| 32 | `physics.rdkit_strain_pbf_angstrom` | Distance from the best-fit plane | Included |
| 33 | `physics.rdkit_strain_n_unspecified_stereo` | Number of unspecified stereocenters | No default function |
| 34 | `physics.mace_n_conformers` | Number of conformers evaluated by the model | No default function |
| 35 | `physics.mace_strain_median_kcal` | Median model strain energy | Included |
| 36 | `physics.mace_strain_max_kcal` | Maximum model strain energy | Included |
| 37 | `physics.mace_mmff_gap_kcal` | Energy gap between two minimized conformations as evaluated by the model | Included |

### Biology

| No. | Full column name | Description | Status in both formulas |
|---|---|---|---|
| 38 | `biology.boltz2_affinity_pred_value` | Numerical estimate of binding affinity | Included |
| 39 | `biology.boltz2_affinity_probability_binary` | Predicted probability of binding | Included |
| 40 | `biology.boltz2_confidence_score` | Overall model confidence in the predicted structure | Included |
| 41 | `biology.boltz2_iptm` | Confidence in the relative placement of components | Included |
| 42 | `biology.boltz2_ligand_iptm` | Confidence in ligand placement within the complex | Included |
| 43 | `biology.boltz2_complex_iplddt` | Local confidence at the complex interface | Included |

## Limits of interpretation

- Some chemistry scores summarize several descriptors. Column count therefore overstates the number of independent sources of evidence when they overlap.
- The reported strain concerns conformations of the molecule itself. It cannot establish receptor binding on its own.
- The first two biological features estimate binding. The other four concern structural confidence. One DRD2 sample had no biological output.
- These 43 columns contain no direct measurements of functional effect, tissue exposure or comprehensive safety. The [comparison report](../results/fingerprint_baselines/summary.md) covers results for other V1 labels separately.
