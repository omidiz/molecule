# ChEMBL 37 | Within-assay coverage and provenance

**002.5 · 2026-12-13 · [T-03](DECISIONS.md#t-03) · [Second return verified](reviews/002-context37-results.md). Interpretation remains open.**

[Scope discussion](reviews/002-chembl37-follow-up-options.md) · [First audit](CHEMBL-AUDIT.md) · [Fixed notebook and recovery](KAGGLE.md#fixed-v2-notebook) · [Entry point](../scripts/kaggle_v2.py) · [Grouping](../scripts/v2/context_sql.py) · [Reporting](../scripts/v2/context_audit.py)

## What changes the interpretation?

The first audit found 6,115 direct targets with at least two registered binding forms and 1,200 with at least two functional forms. Those forms could have been tested in different assays or measured in different units. For each class separately, count how many of those targets have at least one assay measuring at least two distinct forms for the same standardized type and unit. Report both counts before calculating any fraction. Each target contributes at most once to each class numerator and denominator. An empty denominator leaves the fraction undefined.

A second question concerns the recurrence of one registered form on one target across documents. For example, X and Y might occur together in document 1, X alone in document 2 and Y alone in document 3. Both recur. The comparison between X and Y occurs only once. This job never constructs unordered pairs of forms. A document can describe multiple experiments or a deposition. Multiple documents can reuse the same observations.

## Three views

| View | Population | Purpose |
|---|---|---|
| before | All activities assigned assay type B or F, including failed numeric checks | Compare original and standardized relations, metadata and source composition before filtering. The first audit's linked view required form and target IDs. |
| screened | The [original ordered screen](../scripts/v2/chembl_sql.py) using the assay document | Describe local coverage across the broader range of systems. Keep target type and assignment confidence visible. |
| direct | Screened rows with SINGLE PROTEIN and confidence 9 | Compare to the direct reference denominators above. The restriction can change which functional systems are represented. |

These populations are nested. Never sum their counts. B and F denote assay classes. The thirteen areas and nine scientific claims remain open. No desirability criterion, assay preference or training population follows from these views.

## Eight files and their denominators

- **run.json** records the audit ID, revision, Python and SQLite versions, script and output digests, input provenance, job resources and status. **summary.md** gives the target counts for each class in screened and direct.
- **relations.csv** covers the before view. Each row aggregates one class, assay source, standardized type, original and standardized relation categories and first exclusion or retention reason. Null and space-only relations are blank. Exact operators are retained individually, with other strings grouped as other. Upper bounds, text in either text field, numeric standard storage and unequal non-null raw relation strings are overlapping indicators. A text field can coexist with a numeric value. A range need not use one relation symbol. No blank is promoted to equality.
- **metadata.csv** counts activity rows by view, class, target type and confidence. Compare activity and compound-record routes with the assay document and assay source separately. For each route, unknown means at least one missing ID. Diff requires two present unequal IDs. Matching rows equal total minus unknown minus diff. The document link checks DOCS separately. DOI, PubMed, patent and year count populated attributes of that link. Other fields count recorded context or flags. Variant −1 is unclassified. Missing variants cannot establish wild type. Zero parameter rows for an activity means no linked assay parameter was found. Repeated activities give more weight to an assay.
- **sources.csv** groups activity rows by view, class, assay source and assay document type. It reports missing assay document IDs, distinct non-null IDs and rows under the largest single ID within that stratum. Divide top document rows by rows with a known ID for a conditional share. Distinct documents and maxima are not additive across strata. A blank document type can accompany a known ID.
- **assay_coverage.csv** has one row per observed target and class in screened and direct. Forms are distinct MOLREGNO within TID and class. A group fixes target, class, assay, trimmed standardized type and unit. Multi groups contain at least two distinct forms. Multi assays count distinct assays with such a group. Quantities count distinct (form, type, unit) within that target and class. Recurring quantities occur under at least two distinct assay document IDs. Recurring forms count each form once if any one quantity recurs. Neither a changed unit nor an extra assay in the same document creates recurrence.
- **context.csv** aggregates those groups by view, class, standardized type and unit. For multi groups, no, partial and full conditions partition groups according to whether none, some or all activity rows have a recorded condition value. Varying signatures counts groups with at least two different observed sets of condition tuples. It can overlap partial or full. A signature is the sorted distinct set of original property (type, relation, value, units, text) tuples with RESULT_FLAG 0 and a value or nonblank text. Flag 1 is recorded only as a dependent-result indicator. An extra reported field or a different unit can change a signature. A difference warrants inspection. Complete agreement on recorded fields cannot prove matching protocols.
- **provenance.csv** counts forms with B and F on the same target in screened and direct, without requiring the same endpoint across classes. Three exclusive columns partition shared forms within each target. Single doc means exactly one assay document across both classes. Multiple with common means several documents with at least one containing both classes. Disjoint docs means no shared document. Targets without shared forms have no row here. Use assay coverage for the full target denominator.

## Execution and checks

The owner approved design and implementation. A real run takes place only on Kaggle when the owner launches the two fixed cells. Cell 1 updates main. After a preview and synthetic check, cell 2 uses the [attached release or resumable download](KAGGLE.md#chembl-37-download-recovery) with the same pinned ChEMBL 37 digest. Internet and the existing Kaggle secret are required. The initial storage check budgets up to 42 GiB for a fresh download. The successful audit took 2,115.92 seconds. Peak scratch usage remains unmeasured. Keep free space available for SQLite temporary files. The first scan's elapsed time is historical.

Four CPU workers handle disjoint activity ranges and then disjoint target ranges. No GPU is required for SQLite aggregation. Child tables are collapsed to one row per parent key before joins. Each shard checks the joined B/F total against the original B/F count. All shards contribute to each target range before counting distinct forms and documents. The [live monitor](CHEMBL-AUDIT.md#live-progress) reports resource use and phase progress. Uneven target sizes can affect ETA.

The runner checks release counts, report totals and partitions against the [first return](../results/v2/002/chembl37-20261213T063753855770Z/). Reference counts include 6,266,525 blank standardized functional relations, 83,299 shared screened form–target combinations and 46,845 direct. A failed check blocks automatic publication. Only the eight completed files under results/v2/002/context37-&lt;UTC&gt;/ may be returned by this job. The original chembl37- folder cannot satisfy it. A retry reuses one completed context37- folder and checks the manifest and hashes. Wait for the GitHub verification message and link.

Offline checks use only synthetic records for this audit. Run `python scripts/kaggle_v2.py --dry-run` or `python scripts/kaggle_v2.py --smoke` from the repository root. Neither publishes. The tests compare the seven report digests for one and four workers. After a real return, verify the code and result commits, manifest and denominators before interpretation. Document recurrence leaves independence, overlap with V1, response direction, agreement of values and generalization unresolved. No automatic follow-on study or stage change.

**Sources** · [EMBL-EBI release schema](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/schema_documentation.txt) · [ChEMBL data curation](https://pmc.ncbi.nlm.nih.gov/articles/PMC4607714/) · [Experimental units](https://pmc.ncbi.nlm.nih.gov/articles/PMC5902037/). Reference aggregates derive from [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI, under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).

## Download interruption

**2026-12-13 · Owner-reported Kaggle attempt at 13:01:57 UTC · Input acquisition failed**

The notebook screenshot shows `--context --jobs 4 --download` and `urllib.error.URLError: <urlopen error [Errno 111] Connection refused>` in the archive request. The final notebook exception reports the child process exit. The screenshot does not establish which network component refused the connection, how many bytes persisted or which commit ran. The database scan had not started. The [pre-recovery code](https://github.com/omidiz/molecule/blob/2f1517a3d25dbf888239da5126cbf77c2702aebf/scripts/v2/chembl_input.py) is the repository reference at review time.

The [recovery procedure](KAGGLE.md#chembl-37-download-recovery) extends retry spacing and permits an attached copy of the exact archive. Tests simulate four refusals followed by a valid resume, persistent refusal, HTTP throttling, a cut transfer, a permanent HTTP failure, ambiguous inputs and an incorrect digest. These checks cannot establish connectivity from Kaggle. The [subsequent verified return](reviews/002-context37-results.md#verified-return) completed on the EBI archive path. The earlier failure remains part of the execution history. T-03 and all counting definitions remain unchanged.

**Recovery checks.** The offline suite in a temporary Git repository reported `1418 passed in 550.76s (0:09:10)`. Ruff lint and format checks passed for the changed Python files. No live archive download or real audit ran during this verification.

## Offline implementation record · 2026-12-13

- The one-worker and four-worker synthetic runs produced identical hashes for the six CSV reports and summary. The fixture includes repeated rows, multiple child records, dependent results, unknown links, discordant routes, a blank relation, mixed quantities and all three document patterns.
- A separate small check compared SQL with independent Python counts for 208 synthetic rows in eight shards. All columns of the within-assay, condition and shared-document tables matched in screened and direct. This check provides no estimate of real coverage.
- The full offline suite reported `1360 passed, 51 skipped in 714.06s (0:11:54)`. The 51 Git ignore-rule checks required a Git directory. They were run separately in a temporary Git repository with the same files and reported `51 passed, 53 deselected in 0.66s`. Ruff checks and formatting checks passed for the changed Python files. Publication and retry tests used a local Git remote.
