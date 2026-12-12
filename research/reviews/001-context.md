# Why can the same molecule change rank?

**Stage 001 · 2026-12-12** · [Three open definitions](../stages/001-desirability.md) · [Literature review](001-scoring.md) · [Project status](../README.md)

**Finding.** A fixed calculation can give a structure a target-independent score. Yet the V1 data include pairs of molecules that must rank in opposite orders to match the labels for two receptors. To reflect both choices correctly, target identity must influence the decision somewhere. How to represent that dependence remains open.

## 1. A real pair from V1

For illustration, suppose meeting the earlier binding cutoff is the sole criterion for preference. This example clarifies definition A. It makes no commitment to that threshold in V2.

| Structure | QED in both files | DRD2 label | 5-HT2A label |
|---|---:|---:|---:|
| A · lines 556 and 531 | 0.62816 | 0 | 1 |
| B · lines 706 and 711 | 0.353745 | 1 | 0 |

- For **DRD2**, B ranks above A.
- For **5-HT2A**, A ranks above B.
- Sorting by decreasing QED puts A first in both cases. [QED](https://pmc.ncbi.nlm.nih.gov/articles/pmid/22270643/) describes similarity to a reference distribution of drug properties. The example does not test QED against its original objective.

**Reasoning.** One fixed ordering can agree with only one of these preferences. A tie represents neither strict preference. Even target-specific cutoffs cannot reverse the order while retaining a higher-is-better interpretation. A single method could yield different rankings by accounting for the application. This example leaves open whether to use a shared model, separate models or another way of representing context.

## 2. How often does this pattern occur in the available outputs?

### Observations

The V1 step 5 files for [DRD2](https://github.com/omidiz/molecule/blob/f836d9173d365ce9e2e874ab6c154659968475c6/results/step5_planner/neuro-drd2/oof_predictions.csv) and [5-HT2A](https://github.com/omidiz/molecule/blob/f836d9173d365ce9e2e874ab6c154659968475c6/results/step5_planner/neuro-5ht2a/oof_predictions.csv) each have 1,000 rows with 1,000 unique `smiles` strings. Exactly 41 strings appear in both files.

| DRD2 label | 5-HT2A label | Shared count | Interpretation limited to these labels |
|---:|---:|---:|---|
| 1 | 1 | 32 | Both targets met the cutoff. |
| 1 | 0 | 2 | Only DRD2 met the cutoff. |
| 0 | 1 | 7 | Only 5-HT2A met the cutoff. |
| 0 | 0 | 0 | No examples in this overlap. |

Labels differ for **9 of the 41 matches**. Pairing each of the two structures in the second group with each of the seven in the third gives **14 pairs with reversed preferences**. Section 1 shows one example. These 14 comparisons share nine structures and are statistically dependent.

For each of the 41 matches, the two files agree on `qed:score` and `cns_mpo4:score`. The corresponding `:prob` columns differ for all 41 matches. The [reporting code](https://github.com/omidiz/molecule/blob/f836d9173d365ce9e2e874ab6c154659968475c6/src/molcompat/benchmark/report.py#L244-L255) stores ranking scores and probabilities separately. The [method definitions](https://github.com/omidiz/molecule/blob/f836d9173d365ce9e2e874ab6c154659968475c6/src/molcompat/benchmark/methods.py#L714-L718) show that the stored CNS-MPO4 score is divided by four. Probability differences alone establish neither a rank reversal nor evidence that a model learned the biology of the target.

<details>
<summary>Locations of all nine discordant records in the two step 5 files</summary>

Line numbering starts at one and includes the header. The last two columns agree across files and retain the recorded precision.

| DRD2 line | 5-HT2A line | DRD2 label | 5-HT2A label | `qed:score` | `cns_mpo4:score` |
|---:|---:|---:|---:|---:|---:|
| 556 | 531 | 0 | 1 | 0.62816 | 0.70963 |
| 559 | 537 | 0 | 1 | 0.538043 | 0.778657 |
| 706 | 711 | 1 | 0 | 0.353745 | 0.458333 |
| 715 | 725 | 1 | 0 | 0.54454 | 0.750598 |
| 757 | 753 | 0 | 1 | 0.322941 | 0.458333 |
| 776 | 792 | 0 | 1 | 0.696222 | 0.756929 |
| 786 | 802 | 0 | 1 | 0.704004 | 0.777468 |
| 798 | 809 | 0 | 1 | 0.673501 | 0.703657 |
| 956 | 959 | 0 | 1 | 0.667065 | 0.922346 |

</details>

### Reading the evidence and its limits

- The [DRD2 report](https://github.com/omidiz/molecule/blob/f836d9173d365ce9e2e874ab6c154659968475c6/results/step5_planner/neuro-drd2/report.md#L69) and [5-HT2A report](https://github.com/omidiz/molecule/blob/f836d9173d365ce9e2e874ab6c154659968475c6/results/step5_planner/neuro-5ht2a/report.md#L69) both used ChEMBL 37 and a working cutoff of 6. V1 takes the [median pChEMBL for each ChEMBL molecule ID](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/data/neuro.py#L317-L341). When several IDs map to one standardized structure, it [keeps the highest median before classification](https://github.com/omidiz/molecule/blob/8da34f2aad15ae3860ffe43000c30da5b314b39f/src/molcompat/data/neuro.py#L390-L403). A value of at least 6 gives label 1. Label 0 means below that boundary. Some binding may still occur. See the [worked example](001-ground-truth.md).
- We matched exact `smiles` strings only. Each key was unique within its file. We counted all four combinations of `label` after matching. No further normalization of structures, salts or alternative representations was performed. The count of text matches may differ from the full chemical identity overlap.
- The step 6 files for [DRD2](https://github.com/omidiz/molecule/blob/f836d9173d365ce9e2e874ab6c154659968475c6/results/step6_boltz2/neuro-drd2/oof_predictions.csv) and [5-HT2A](https://github.com/omidiz/molecule/blob/f836d9173d365ce9e2e874ab6c154659968475c6/results/step6_boltz2/neuro-5ht2a/oof_predictions.csv) each contain 120 rows. The same key produced zero matches, precluding this paired comparison in those outputs.
- [Accepted measurements](https://github.com/omidiz/molecule/blob/f836d9173d365ce9e2e874ab6c154659968475c6/src/molcompat/data/neuro.py#L10-L21) could be Ki, Kd or IC50. These CSVs do not establish distance from the cutoff, variability across repeats or comparability of assay conditions. Label changes may reflect real differences, assay heterogeneity or sensitivity to the cutoff.
- The comparison concerns recorded labels. It cannot estimate a rate of biological selectivity, model superiority or the likelihood of drug success. Equal labels also leave the order of binding strengths unresolved.

## 3. What can change even when the target stays fixed?

### Definition B · Tissue-dependent response

**Published observation.** [Shang and Brown, Science, 2002](https://pubmed.ncbi.nlm.nih.gov/11923541/) found that tamoxifen recruited transcriptional corepressors in mammary cells. In endometrial cells, the same molecule recruited coactivators for a subset of genes in an estrogen-like manner.

**Interpretation.** Even for the same molecule and estrogen receptor pathway, cell type and the response being observed matter. These results concern the cellular systems and genes studied. They cannot independently predict clinical outcomes.

### Definition C · Preference depends on the outcome

**Published observation.** The [STAR trial update at a median follow-up of 81 months, Tables 2 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC2935331/) reported different orderings for two outcomes among postmenopausal women at increased risk of breast cancer. Values below are average annual rates per 1,000 women in that study.

| Outcome | Tamoxifen | Raloxifene | Group with the lower rate for this outcome |
|---|---:|---:|---|
| Invasive breast cancer | 4.04 | 5.02 | Tamoxifen |
| Thromboembolic events | 3.30 | 2.47 | Raloxifene |

**Interpretation.** Even with known rates, an overall ranking requires judgments about the relative importance of outcomes and acceptable risk. Simply adding or subtracting rates cannot establish the value or severity of different events. STAR illustrates competing criteria in a treatment comparison for a defined population. On its own it cannot validate molecular predictions of effect, exposure and safety.

### One property, two meanings

Consider brain penetration. When an effect requires the compound to reach the brain, [unbound exposure at the relevant site](https://pubmed.ncbi.nlm.nih.gov/30854983/) matters. For a peripheral effect, [limiting entry into the central nervous system](https://pubmed.ncbi.nlm.nih.gov/25027378/) may help reduce adverse effects. Greater penetration has no uniform advantage across these applications. Appropriate exposure and quality of evidence remain application-specific.

## 4. What information should a claim specify?

Rankings can change when biological behavior changes, when decision criteria change or when both change together.

```mermaid
flowchart TD
    M["Molecular structure"] --> P["Structural properties"]
    M --> B["Response or exposure"]
    C["Target, tissue and time"] --> B
    B --> E["Available evidence and uncertainty"]
    P --> E
    C --> V["Desired effect and relevant risks"]
    E --> D{"Enough evidence for this application?"}
    V --> D
    D -->|Yes| R["Documented preference or tie"]
    D -->|No| U["Identify missing evidence"]
```

The diagram describes a claim while leaving model inputs open. For instance, if the task is to predict functional response, reserve that sample's experimental outcome for independent evaluation.

| Definition | Context that clarifies the question | Reference evidence | When does the result remain unknown? |
|---|---|---|---|
| A · Binding | Specified target and comparable assay type | Independent binding data with known conditions | Two molecules share a class and we seek their exact ordering from labels alone. |
| B · Function | Tissue or system, desired direction, magnitude and timing | Corresponding functional assay | We know only binding, or the assay system differs from the intended application. |
| C · Effect, exposure and safety | Site and timing of effect, exposure conditions, relevant outcomes and preferences | Matched evidence across all three dimensions | One dimension is missing or there is no criterion for resolving a conflict. |

**Provisional implication for a single function.** One method could yield an appropriate ranking for each application. The V1 example limits the idea of one fixed ranking across targets. How much context is necessary, whether one number suffices per application and which methods generalize to a new setting all remain unknown.

**Open question for discussion.** If we have binding information for two molecules but incomplete functional or exposure data, which claims should we allow? It may be possible to assess binding while reporting overall desirability as unknown. An unknown result differs from a low score or a tie.

[Decision log](../DECISIONS.md) · [Return to stage 001](../stages/001-desirability.md)
