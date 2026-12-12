# Evidence for 24 approaches to molecular scoring and comparison

[Review synthesis and methods](001-scoring.md) · [Stage 001](../stages/001-desirability.md) · [Research question](../README.md)

**How to read the tables.** The entries range from simple rules to predictive models and decision analysis. Each row represents an approach or a closely related family. The order carries no scientific ranking. Method names link to primary sources. The third column summarizes the study and the last column gives our interpretation of its limits.

In the [three open definitions](../stages/001-desirability.md), A refers to binding, B to functional effect and C to effect considered together with exposure and safety. Values and thresholds here belong to the cited studies. V2 has no chosen cutoff.

## 1. From absorption to drug-likeness

MW denotes molecular weight, logP lipophilicity, PSA polar surface area, and HBD and HBA the counts of hydrogen bond donors and acceptors. The prefix c indicates a calculated value.

| Method and source | Inputs and meaning of output | Reported evaluation | Limit for our question |
|---|---|---|---|
| 01 · [Lipinski's rule of five, 1997](https://doi.org/10.1016/S0169-409X%2896%2900423-1) · [2001 republication](https://pubmed.ncbi.nlm.nih.gov/11259830/) | MW, lipophilicity, HBD and HBA flag a higher likelihood of poor absorption or permeation. | Empirical rule based on drug property distributions and experience with solubility and permeability. | Violation counts alone cannot rank efficacy, safety or likelihood of approval. |
| 02 · [Veber, 2002](https://pubmed.ncbi.nlm.nih.gov/12036371/) | Rotatable bond count and PSA or total HBD and HBA to assess oral bioavailability. | Rat measurements on over 1,100 candidates linked flexibility and polarity to the outcome. | Transfer to humans, a target tissue or a nonoral application needs separate evidence. |
| 03 · [Bioavailability Score, 2005](https://pubmed.ncbi.nlm.nih.gov/15857122/) | Martin estimated the probability of oral bioavailability exceeding 10% using predominant charge and, depending on group, PSA or the rule of five. | Group frequencies in rats, with additional checks using cellular permeability and published human data. | The probability of exceeding a threshold differs from the fraction absorbed or the bioavailability of an individual molecule. |
| 04 · [QED, 2012](https://pmc.ncbi.nlm.nih.gov/articles/pmid/22270643/) | Geometric mean of desirabilities for MW, ALOGP, HBD, HBA, PSA, rotatable bonds, aromatic rings and structural alerts. Entropy-based weighting schemes were also examined. | Reference distributions from 771 approved oral drugs, comparisons with rules and judgments by 79 chemists on 17,117 compounds. | Chemical appeal as a starting point for further work does not establish an effect on a specific target. |
| 05 · [DrugMetric, 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11229036/) | Distance in a learned chemical space using a variational autoencoder, Gaussian mixture model and ensemble learning. | Compared score distributions across clinical drugs, ChEMBL, ZINC and GDB, including comparisons with QED. | Library membership does not establish therapeutic failure. Separating data sources can be mistaken for separating outcomes. |

**Interpretation.** Two molecules may both pass a rule and receive different QED rankings. The reference distributions help explain the difference. It does not reveal the direction of biological effect.

## 2. Access to the central nervous system

CNS refers to the central nervous system and BBB to the blood–brain barrier. TPSA estimates polar surface area from topology. LogD describes distribution between two phases at a given pH. The pKa relates to ionization.

| Method and source | Inputs and meaning of output | Reported evaluation | Limit for our question |
|---|---|---|---|
| 06 · [CNS MPO, 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC3368654/) | Sum of six desirabilities for MW, ClogP, ClogD at pH 7.4, TPSA, HBD and pKa of the most basic center, on a scale from zero to six. | 119 marketed CNS drugs, 108 candidates and 11,303 other compounds. Examined whether high scores coincided with favorable laboratory properties including permeability and metabolic stability. | Matching a desired CNS profile alone cannot determine free tissue concentration, receptor function or clinical success. |
| 07 · [CNS pMPO, 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4716604/) | Weighted desirabilities based on distributions and statistical boundaries for TPSA, HBD, MW, cLogD and pKa of the most basic center. | Classified oral drugs by CNS category in a test set, compared with a Bayesian model and examined BBB penetration. | Evidence for brain entry varied across groups. Absence of reported penetration cannot prove exclusion. |
| 08 · [BOILED-Egg, 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5089604/) | Two regions in WLOGP–TPSA space for passive intestinal absorption and passive BBB penetration. | Human absorption data for 660 molecules and blood–brain partition data for 260 molecules, with cross-validation. | These are distinct decisions. Two descriptors cannot establish active transport or changes in free concentration over time. |
| 09 · [BBB Score, 2019](https://pubmed.ncbi.nlm.nih.gov/31603678/) | Piecewise functions of aromatic ring count, heavy atom count, a composite of MW with HBD and HBA, TPSA and pKa. | For BBB penetration, authors reported an area under the ROC curve of 0.86 versus 0.61 and 0.67 for two MPO versions. | The advantage pertains to this dataset and definition of penetration. The original CNS MPO addressed simultaneous alignment of several properties. |

**Check the denominator.** In the original study, 74% of marketed drugs and 60% of the candidates scored at least four. Estimating the probability of reaching the market among all high-scoring compounds would require knowing their outcomes. The 74% figure cannot provide that probability.

A [2016 follow-up by the same group](https://pubmed.ncbi.nlm.nih.gov/26991242/) examined a later wave of candidates. Concurrent changes in selection practices make it difficult to isolate the score's causal contribution. A [separate comparison in 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8260158/) found that even the choice of descriptor software could affect scores and decisions.

## 3. Absorption, distribution, metabolism, excretion and toxicity

ADME covers the first four processes. T in ADMET denotes toxicity. Pharmacokinetics (PK) describes how drug amounts and concentrations in the body change over time. In definition C, ADME properties supply part of the evidence for understanding exposure.

| Method and source | Inputs and meaning of output | Reported evaluation | Limit for our question |
|---|---|---|---|
| 10 · [3/75 rule, 2008](https://pubmed.ncbi.nlm.nih.gov/18691886/) | Association of lipophilicity and polar surface area with the frequency of toxic findings. | Animal tolerability studies of 245 preclinical compounds. A [2020 evaluation of 284 compounds from another company](https://pubmed.ncbi.nlm.nih.gov/32071689/) found different trends across ionization groups. | An association in one chemical population cannot establish human safety for an individual molecule. |
| 11 · [ADMET-score, 2019](https://pubmed.ncbi.nlm.nih.gov/30774861/) | Aggregates 18 admetSAR predictions. Weights depend on model accuracy, endpoint importance and a usefulness index. | Compared group means for approved DrugBank drugs, ChEMBL compounds and drugs withdrawn for safety reasons. | Group means cannot determine decision error for a new molecule or its effect on a target. |
| 12 · [Human ADME Score, 2026](https://pubmed.ncbi.nlm.nih.gov/43095986/) | Solubility, passive permeability, unbound intrinsic hepatic clearance, P-gp efflux and plasma fraction unbound. Softmin-5 balances the minimum and mean. | Development and evaluation used 32,307 nonclinical and 588 clinical compounds. The approach accepts measured or predicted inputs. | Scores varied across projects and chemical families. The five properties cannot capture all aspects of safety or therapeutic effect. |

**Interpretation.** Measurements and predictions may carry the same property name. Evaluating a score with measured inputs alone leaves the error of a fully predicted version unknown.

## 4. Binding and quality of interaction with a target

These approaches most closely address definition A. A binding pose, a numerical affinity and the ranking of several molecules by binding strength are distinct outputs.

| Method and source | Inputs and meaning of output | Reported evaluation | Limit for our question |
|---|---|---|---|
| 13 · [AutoDock Vina, 2010](https://pubmed.ncbi.nlm.nih.gov/19499576/) | Empirical scoring of binding poses using the three-dimensional arrangement of the molecule and target. | The paper examined pose accuracy on the set used to develop AutoDock 4. | Reproducing a pose cannot establish accurate affinity ranking or functional effect. |
| 14 · [RF-Score, 2010](https://pubmed.ncbi.nlm.nih.gov/20236947/) | A random forest uses protein–ligand atomic contact features to predict affinity. | Compared with other functions on the PDBbind benchmark. | Performance on complexes with available structures may fail to transfer to predicted structures or unseen target families. |
| 15 · [Relative binding free energy, FEP, 2015](https://pubmed.ncbi.nlm.nih.gov/25625324/) | A physical model of the ligand–protein system estimates binding free energy differences between molecules. | Retrospective comparison of 200 ligands and reported use in prospective discovery projects. | V1 conformational strain of the isolated molecule and relative binding free energy in the presence of a protein are different quantities. |
| 16 · [Boltz-2, 2025 preprint](https://pubmed.ncbi.nlm.nih.gov/40667369/) | Joint structure and affinity model using information about the target and molecule. | The authors reported comparisons with experimental readouts across multiple benchmarks. An [independent 2026 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13472093/) found no significant correlation with computational ESMACS estimates in a focused analysis of the top 100 compounds. | Comparing two calculations differs from comparing prediction with experiment. The second report establishes no overall winner. |
| 17 · [Ligand efficiency and lipophilic ligand efficiency, LE and LLE, 2021 evaluation](https://pubmed.ncbi.nlm.nih.gov/33983732/) | Interpret measured potency in relation to molecular size or lipophilicity. | Compared marketed drugs with compounds reported for the same targets, covering 643 drugs, 271 targets and 1,104 drug–target pairs in ChEMBL. | Using observed potency as an input when the same measurement is the outcome introduces leakage. |

**Two methodological tests.** [CASF-2016, published in 2019](https://pubmed.ncbi.nlm.nih.gov/30481020/) assessed numerical scoring, ranking, docking and screening separately across 285 complexes and 25 functions. [LP-PDBBind, 2026](https://pubmed.ncbi.nlm.nih.gov/41486605/) accounted for protein and ligand similarity in data splitting and retrained four methods to study transfer to new complexes. A method can perform well on one task and poorly on another.

## 5. Binding and functional effect

Definition B asks whether a molecule changes system function in the desired direction and to the desired extent. Activating a receptor and inhibiting its response to a stimulus, for example, are different outcomes.

| Method and source | Inputs and meaning of output | Reported evaluation | Limit for our question |
|---|---|---|---|
| 18 · [Separate estrogen receptor binding, agonism and antagonism scores, 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7873171/) | Three types of structural fingerprints and single-task and multitask models. The authors averaged predicted probabilities across relevant assays for each response type. | Over 7,500 compounds across 18 ToxCast assays, followed by external sets of 592 and 966 compounds. External ROC areas ranged from 0.63 to 0.91. | Evaluation covered the studied assays and receptor family. A response classification score leaves magnitude and timing incompletely described. |
| 19 · [Functional classification of GPCR ligands, 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11241240/) | Ligand–receptor contact patterns and a random forest classified agonists, antagonists, inverse agonists and inactive compounds. | Accuracy was 0.76 on the internal test and 0.03 in the initial external evaluation of 120 modeled complexes. | Only six ligands were represented across the 120 complexes. The complexes cannot count as 120 independent molecules. The decline cannot be generalized to all models. |

**Why compare these examples?** The first study aggregated probabilities within response types and kept separate outputs for binding and function. The second showed difficulty transferring to other structures and receptors. Neither establishes that a binding score can substitute for functional observations.

## 6. Multiple criteria and benefit–risk trade-offs

These approaches relate to different parts of definition C. For each, consider which inputs were measured, which were estimated by a model and which preferences came from the decision maker.

| Method and source | Inputs and meaning of output | Reported evaluation | Limit for our question |
|---|---|---|---|
| 20 · [Multiobjective optimization with desirability functions, 2008](https://pubmed.ncbi.nlm.nih.gov/18855460/) | Cruz-Monteagudo and colleagues proposed combining potency, bioavailability and safety in a structure–activity framework. Rank reflects similarity to an optimum representing a compromise across objectives. | The paper proposes a ranking quality index. The abstract reports biological activity and cellular toxicity for a 95-compound example. | The abstract alone cannot establish independent validation of all three components for the same compounds under matched exposure conditions. |
| 21 · [Compound Quality Scores, CQS, 2023](https://pubmed.ncbi.nlm.nih.gov/37660984/) | On-target potency and experimental or predicted PK parameters yield two proxies related to dose and peak concentration. | Compared with ligand efficiency measures in project examples and reported complementary value in those examples. | A peak concentration proxy cannot establish free exposure at the site of action, multidimensional safety or suitability for clinical prescribing. |
| 22 · [Integrating PK and quantitative systems pharmacology, QSP, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12117666/) | Predicted clearance, volume of distribution, unbound fraction and binding affinity, then simulated response for selected candidates. | Examined how generated compounds varied across objectives and how the simulated response changed in the model. | Simulated outcomes depend on model assumptions. Agreement with them alone cannot establish real-world effect and safety. |
| 23 · [Cardiac safety margin relative to exposure, 2003](https://pubmed.ncbi.nlm.nih.gov/12667944/) | Compared preclinical electrophysiology findings with unbound plasma concentrations during clinical use. | Evidence for 100 drugs, with both ion channel and free concentration data for 52. Compared with cardiac changes and clinical reports. | The measure concerns one risk. Incomplete coverage and mechanistic differences limit extending any single boundary to overall safety. |
| 24 · [Stochastic multicriteria acceptability analysis, SMAA, 2011](https://pubmed.ncbi.nlm.nih.gov/21268053/) | Joint analysis of beneficial and adverse clinical outcomes incorporating uncertainty and decision-maker preferences. | Compared two treatments and placebo using response frequency and three adverse reactions from a published study. | The choice concerns treatments with clinical evidence. That information is usually unavailable when evaluating a new molecule. |

## Distinguishing tools from evidence

Three further sources inform the interpretation of the tables. They are outside the count of 24 approaches.

- A [2012 review of multiparameter optimization](https://pubmed.ncbi.nlm.nih.gov/22316157/) describes prior efforts to balance potency, ADME and safety.
- [Decision sensitivity analysis, 2016](https://pubmed.ncbi.nlm.nih.gov/26901568/) asks when heavy reliance on a single criterion makes a choice fragile. This matters when interpreting any single ranking.
- [MolScore, 2024](https://pubmed.ncbi.nlm.nih.gov/38816825/) brings together similarity measures, molecular docking, predictive models and synthetic accessibility. Improving a defined software benchmark score and assessing its biological validity are separate tasks.

[Return to the MolCompat interpretation](001-scoring.md) · [Decision log](../DECISIONS.md)
