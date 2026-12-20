# Does 0.85 mean the same thing in two applications?

[Stage 002.5](../stages/002-data-coverage.md) · 2026-12-14 · Joint interpretation

**Answer.** Equal numbers can support a comparison across applications when the two scales share a defensible interpretation at that level. A common range from zero to one gives no such guarantee. If the only decision is which molecule to prefer within each application, a meaningful local order may already answer it.

The [previous discussion](002-context-and-rank.md) asked whether one ordering could serve two uses. Here we allow the ordering to change and ask whether two outputs can be compared across uses.

## What can be inferred from the same four numbers?

These fictional scores continue the discussion. The subscripts below identify applications. The alternatives being compared across columns are molecule–application combinations.

| Molecule | Application 1 | Application 2 |
|---|---:|---:|
| X | 0.85 | 0.40 |
| Y | 0.60 | 0.85 |

**Assumption.** Only the order within each column is justified, with higher preferred. Even allow the two scales to share their endpoints. We know X₁ > Y₁ and Y₂ > X₂. Choosing two of four positions for the first ordered pair leaves the other positions for the second pair. This gives **six possible strict orders** across the four alternatives. Ties between applications would allow further possibilities.

| Additional evidence | How many strict orders remain? | What becomes comparable? |
|---|---:|---|
| Only common endpoints at 0 and 1 | 6 | Each local winner is known. Either can lead overall. |
| Also a genuinely equivalent reference at 0.50 in both uses | 3 | X₂ is below the reference and the other three are above it. Either local winner can still lead. |
| Also evidence that both reported 0.85 values represent equal value | 0 strictly ordered solutions, one ordering with a tie | X₁ and Y₂ tie above Y₁, which is above X₂. The sizes of the gaps remain open. |

The rows are cumulative. A common reference can resolve a comparison across it while leaving comparisons on the same side open. A molecule present in both data sources is a valid reference for **equal value** only if that equality is justified independently. Different biological uses could give it different values.

**Constructive check.** Keep the first application unchanged. In the second one, leave scores up to 0.50 unchanged and map each larger score s to 0.50 + 0.50(2s − 1)². This strictly increasing transformation fixes 0, 0.50 and 1. It sends 0.85 to 0.745. Apply it to the first column alone instead and the other winner leads.

| Admissible description under local ordering and the three anchors | X₁ | Y₁ | X₂ | Y₂ | Overall leader |
|---|---:|---:|---:|---:|---|
| Original | 0.85 | 0.60 | 0.40 | 0.85 | X₁ and Y₂ tie |
| Transform application 2 | 0.85 | 0.60 | 0.40 | 0.745 | X₁ |
| Transform application 1 | 0.745 | 0.52 | 0.40 | 0.85 | Y₂ |

Any of the six strict orders in the first row of the evidence table can be realized by assigning increasing values inside the common endpoints and interpolating separately for each column. With the extra 0.50 anchor, put X₂ below 0.50 and the others above it. Three placements for Y₂ relative to X₁ and Y₁ remain.

**Boundary of the argument.** If the same strictly increasing change of scale must apply to both columns, equality and order across them are preserved. If both scales already measure the same interval quantity and the relation is known to be positive affine, two distinct matched anchors determine the slope and intercept. Matching the endpoints alone cannot establish that assumption. For a calibrated event probability, the nonlinear change above would alter the forecast. See [Stevens (1946)](https://doi.org/10.1126/science.103.2684.677) and the [earlier analysis of component scales](002-desirability-and-scales.md).

## A biological example of the missing reference

**Published evidence.** [Hafner et al. (2016), Figure 2a and accompanying text](https://pmc.ncbi.nlm.nih.gov/articles/PMC4887336/) report a threefold increase in division time and a roughly 100-fold increase in the estimated etoposide IC50 in their RPE cell system. Growth-rate metrics varied much less in that example. This result concerns a particular system and readout.

**Separate arithmetic illustration.** Suppose the reported fraction is one minus the final treated cell count divided by the final untreated count. Assume equal starting counts within each comparison and a common observation time. The two examples are invented.

| Setting | Initial count per arm | Final untreated | Final treated | Reduction relative to final untreated | Change in treated count from start |
|---|---:|---:|---:|---:|---:|
| I | 100 | 200 | 30 | 85% | −70% |
| II | 100 | 800 | 120 | 85% | +20% |

Both fractions mean exactly the same proportional reduction relative to the concurrent control. One treated population shrinks while the other grows. The reference for net growth is the initial count. The endpoint counts alone cannot distinguish death from changes in division or establish the value of either outcome. These calculations assign no meaning to individual ChEMBL entries.

## What the current ChEMBL return can tell us

**Observed and derived counts.** In the [second return](../../results/v2/002/context37-20261213T172347132986Z/context.csv), filter to `view = direct` and the literal unit `%`. Count distinct standardized type strings separately for each assay class and sum the reported columns. The 158 binding and 121 functional labels include 43 strings present in both classes. Spelling and case are preserved. Different strings can describe the same biological mechanism.

| ChEMBL class | Type labels | Activity rows | Groups with ≥2 forms | No recorded conditions | Partial | Full | Varying recorded signatures |
|---|---:|---:|---:|---:|---:|---:|---:|
| Binding | 158 | 509,027 | 34,737 | 22,330 | 1 | 12,406 | 688 |
| Functional | 121 | 219,995 | 4,883 | 4,155 | 0 | 728 | 85 |

The activity column includes single-form groups. Condition columns refer only to multi-form groups. A group fixes target, class, assay, standardized type and unit. The [audit definitions](../CONTEXT-AUDIT.md) and [SQL](../../scripts/v2/context_sql.py) define a signature using qualifying activity-level properties. Missing entries are excluded when counting distinct observed signatures.

**Deduction.** Of the 4,883 functional multi-form groups, 4,155 (85.09%) have no qualifying condition values. With zero partial groups, all 85 groups with multiple observed signatures are among the 728 fully recorded groups. Thus **643 (13.17%)** have a qualifying value on every row and one observed signature throughout. For binding the corresponding count is **11,718 to 11,719** because the one partial group might contribute to the 688 varying groups. Restricting functional rows to the exact type `Inhibition` leaves 758 multi-form groups, of which 671 have no qualifying conditions and 87 − 15 = 72 have full coverage and one signature.

**Limits.** Matching recorded properties do not establish that the control, baseline, exposure, timing and readout agree. Missing activity properties can coexist with adequate protocol details elsewhere. These counts neither bound the number of valid comparisons nor reveal how many measurements equal 85%. No scale conversion, recurring-pair count or new run was performed.

## Which kind of agreement matters?

| Meaning of 0.85 | Evidence needed across uses | What remains open |
|---|---|---|
| Local ranking score or percentile | Direction and population for each ranking. A percentile also needs a reference distribution and tie convention. | The same percentile can describe different absolute responses. |
| Fraction of a measured effect | The same quantity, reference, units, direction and compatible conditions | A common fraction can conceal differences on another biological endpoint. |
| Probability of an event | Event, horizon, eligible population and calibration evidence in each setting | Equal probabilities can refer to consequences with different value. Pooled agreement can [hide local errors](002-independent-reference.md). |
| Value for a decision | Comparable consequences and independently grounded judgments of equivalence for the relevant decision maker | Equal values at one point leave meaningful differences elsewhere unresolved. |

For **A1, B1 and C1**, ranking within a use can suffice. Comparing alternatives across uses requires a reason to order them together. **A2, B2 and C2** require interpretable differences on the quantity or value scale being claimed. **A3, B3 and C3** require outcome evidence in the relevant settings, including linked outcomes for a joint event. The same geometric or arithmetic expression in both applications would leave the meaning of its component scales and final output to be justified.

**Open decision.** Does the intended choice compare molecules within one use, allocate resources across uses, or quantify the size of the advantage? These decisions require different levels of comparability. No scale, anchor, formula, application, experiment or stage transition has been selected. All thirteen areas and nine claims remain open in 002.5.

**Attribution.** Aggregate counts derive from [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
