# Can a strong property compensate for a weak one?

**Stage 001 · 2026-12-12** · [Definitions A, B and C](../stages/001-desirability.md) · [Application context](001-context.md) · [Decision log](../DECISIONS.md)

**Working interpretation.** First specify the claim. A concern about safety need not erase evidence of binding. It can, however, prevent a favorable conclusion about overall suitability if it violates a requirement of that application. Missing evidence leaves a different question open. No requirement, threshold, weighting scheme or scoring rule has been adopted for V2.

## A ranking can hide a weak component

The following profiles are fictional. We assume five comparable desirability scales from 0 to 100 with higher values preferred. Chemistry, physics, biology, pharmacokinetics (PK) and safety are labels from the discussion, without agreed operational definitions. The values are neither measurements nor probabilities.

| Profile | Chemistry | Physics | Biology | PK | Safety | Arithmetic mean | Geometric mean |
|---|---:|---:|---:|---:|---:|---:|---:|
| X · original example | 95 | 98 | 99 | 93 | 10 | 79 | 61.18 |
| Y · balanced comparison | 70 | 70 | 70 | 70 | 70 | 70 | 70 |
| Z · second comparison | 60 | 60 | 60 | 60 | 60 | 60 | 60 |

For this illustration only, each entry has equal weight. We chose Y and Z solely for comparison. No acceptance threshold is implied.

- **X versus Y.** The arithmetic mean ranks X first. The geometric mean ranks Y first. A change in aggregation reverses this preference without changing any evidence.
- **X versus Z.** Both means rank X first, despite its safety value of 10. The geometric mean penalizes that low positive value more strongly here, yet still permits compensation. An exact zero in an ordinary geometric mean with positive weights is a separate mathematical case. A missing value has no such meaning.
- **Without an agreed trade-off.** X is stronger on four dimensions and weaker on one. Neither X nor Y dominates the other. Y beats Z on every dimension. We can therefore make one clear comparison while leaving others unresolved.

The [OECD and JRC handbook on composite indicators](https://www.oecd.org/content/dam/oecd/en/publications/reports/2008/08/handbook-on-constructing-composite-indicators-methodology-and-user-guide_g1gh9301/9789264043466-en.pdf#page=35) discusses trade-offs in linear and geometric aggregation. The [UK multi-criteria analysis manual, Appendix 2](https://assets.publishing.service.gov.uk/media/5a790545e5274a2acd18b975/1132618.pdf#page=117) explains why comparisons can remain partial when compensation is disallowed. Both are methodological references. Neither sets a drug safety standard.

## What if the safety evidence changes?

Keep X's first four entries fixed. Changing what is known about the fifth entry can change the conclusion even when the other properties are excellent.

| Evidence state | What can be said | Unsupported inference |
|---|---|---|
| A safety desirability of 10 with no endpoint definition | The example assigns a low value. Its meaning requires the endpoint, direction, evidence quality and application. | “10% safe”, a probability of toxicity, or automatic rejection |
| A model warning or structural alert | Report the signal, source and uncertainty. Its relevance needs independent support. | A confirmed adverse outcome |
| A reliable observation violates a previously justified, essential condition | Under that specific condition, X cannot qualify for that application. Its binding result can still be reported. | That X fails every possible application |
| Safety information is absent or too uncertain to resolve the condition | The joint claim remains unresolved. Report whichever narrower claims have adequate evidence. | A pass, a failure, or a tie |
| Evidence supports meeting the condition | That particular obstacle is resolved within the evidence's scope. | Overall suitability without adequate effect and exposure evidence |

**A missing-data trap.** If we omit the 10 and average the other four entries equally, the arithmetic mean rises from 79 to 96.25 and the geometric mean from 61.18 to 96.22. The molecule has acquired no favorable evidence. The new numbers summarize four dimensions and answer a different question. In the geometric example, omission alone moves X from below Y to above Y.

## Which claim is being judged?

```mermaid
flowchart TD
    Q["Specify the application and claim"] --> D{"What is being compared?"}
    D -->|Binding| A["Assess comparable binding evidence"]
    D -->|Function| B["Assess the intended response in context"]
    D -->|Joint suitability| C{"Evidence for effect, exposure and safety?"}
    C -->|Insufficient| U["Report what remains unknown"]
    C -->|Sufficient| R{"Does an agreed essential condition fail?"}
    R -->|Yes| F["Record the specific conflict"]
    R -->|No or none defined| T["Identify trade-offs and unresolved preferences"]
    A --> N["Limit the conclusion to the evidence"]
    B --> N
    F --> N
    T --> N
    U --> N
```

This diagram separates claims for discussion. It does not specify a scoring pipeline.

- **A · Binding.** Independent, comparable binding measurements can support a binding claim. The five entries in X alone supply no such measurements.
- **B · Functional effect.** Independent evidence of response direction and magnitude in the relevant system is needed. Exposure and safety remain separate disclosures.
- **C · Effect, exposure and safety.** A favorable joint claim requires matched evidence across those dimensions and a way to resolve relevant conflicts. Even a complete profile can leave a preference undecided.

The [FDA benefit–risk overview](https://www.fda.gov/media/152506/download) describes evidence, therapeutic context, risk management and uncertainty in regulatory judgments. That scope differs from discovery ranking. [Segall and colleagues](https://pubmed.ncbi.nlm.nih.gov/26901568/) examined how uncertain criteria can change compound prioritization. These sources motivate asking how a condition is justified and how sensitive a choice is to it.

## What V1 actually did

The [V1 formula](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/src/molcompat/formula/model.py#L1-L17) skips missing features and empty layers and renormalizes the remaining weights. Its documentation warns that different subsets do not share a calibrated scale. The [score implementation](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/src/molcompat/formula/model.py#L214-L226) returns an undefined value when no feature is usable. V1 did not have the five dimensions of the example as five separate layers.

The [veto mechanism](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/src/molcompat/formula/gate.py#L13-L42) operates separately from the geometric mean. In `off` mode flags leave the total unchanged. In `soft` mode a penalty depends on the number of vetoing layers. In `hard` mode any veto sets an otherwise defined total to zero. [The benchmark](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/src/molcompat/benchmark/methods.py#L373-L389) can also replace a fitted gate at prediction time for comparison.

Each link below points to a saved full-data fit. The counts come from `meta.fit.n_vetoed_rows` and `meta.fit.n_samples`. The mode comes from `gate.mode`.

| V1 step | Saved task | Mode | Rows flagged / rows fitted |
|---|---|---|---:|
| 4 v3 | [clintox-tox](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/results/step4_v3_benchmark/clintox-tox/formula.json) | `soft` | 81 / 1398 |
| 4 v3 | [clintox-approved](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/results/step4_v3_benchmark/clintox-approved/formula.json) | `soft` | 81 / 1398 |
| 4 v3 | [approved-withdrawn](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/results/step4_v3_benchmark/approved-withdrawn/formula.json) | `soft` | 125 / 2175 |
| 5 | [neuro-drd2](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/results/step5_planner/neuro-drd2/formula.json) | `soft` | 27 / 1000 |
| 5 | [neuro-5ht2a](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/results/step5_planner/neuro-5ht2a/formula.json) | `soft` | 22 / 1000 |
| 6 | [neuro-drd2](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/results/step6_boltz2/neuro-drd2/formula.json) | `off` | 0 / 120 |
| 6 | [neuro-5ht2a](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/results/step6_boltz2/neuro-5ht2a/formula.json) | `off` | 0 / 120 |

**Limits.** These records describe fitted settings. They do not measure the benefit of a hard safety condition. The [V1 chemistry layer](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/src/molcompat/layers/chemistry.py#L34-L54) defaults to PAINS alerts, while [backend layers](https://github.com/omidiz/molecule/blob/97b090dd31c76e43ed376ed01f9412a760b23162/src/molcompat/layers/backend_layer.py#L24-L30) ship without veto rules. [An independent analysis of PAINS](https://pubmed.ncbi.nlm.nih.gov/28165734/) found important limitations even for identifying assay interference. A layer flag cannot be read as a clinically observed safety event. Zero flagged rows give no assurance of safety.

## Open decision

A trade-off, an essential condition and insufficient evidence have different consequences. A candidate question for discussion is **what observation, in which application, would justify treating a particular weakness as disqualifying even if every other property were favorable?** If no such observation is justified, we can leave the comparison open.

The numerical examples illustrate reasoning only. No V2 formula, safety cutoff, experiment or next stage has been selected.
