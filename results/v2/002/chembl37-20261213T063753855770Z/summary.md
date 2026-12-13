# ChEMBL 37 | Binding and functional coverage

Of 24,527,044 activity rows, 21,540,378 are B or F. 21,540,378 have form and target IDs and 9,948,692 pass the numeric screen.

| Scope | Unit | B only | F only | Both | Union |
|---|---|---:|---:|---:|---:|
| linked | form | 1,086,501 | 1,164,347 | 538,316 | 2,789,164 |
| linked | form_target | 3,212,607 | 10,119,683 | 217,027 | 13,549,317 |
| screened | form | 962,612 | 977,510 | 343,002 | 2,283,124 |
| screened | form_target | 2,265,834 | 4,393,098 | 83,299 | 6,742,231 |
| direct | form | 748,210 | 317,332 | 130,841 | 1,196,383 |
| direct | form_target | 1,472,358 | 949,423 | 46,845 | 2,468,626 |

Distinct forms with both classes on at least one common target

- linked · 161,539
- screened · 68,150
- direct · 39,300

Forms match by molregno. Form overlap allows different targets. Form-target overlap requires the same tid. The direct subset also requires single-protein assignments with confidence 9. See research/CHEMBL-AUDIT.md.

These counts do not establish matched protocols, independent replicates, negative outcomes or performance on any of A1 through C3.

Source: [ChEMBL 37](https://www.ebi.ac.uk/chembl/), EMBL-EBI. Grouped and filtered counts under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/).
