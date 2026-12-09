# artifacts/

The repository's tracked, compact cache (written by `molcompat.artifacts`, normally through
`python scripts/kaggle_run.py`; never edit by hand).

- `cache/<backend>/shards/shard_<step>/<provider>@<fingerprint>/` holds a provider's manifest and
  `part-*.jsonl` files: scalar feature rows only (`rdkit_strain`, `mace`, `esm2`, `boltz2`). One
  directory per step; every file is immutable and an export only adds rows that are not tracked yet.
- `snapshots/` holds the dataset snapshots the loaders look for by name (`clintox.csv.gz`,
  the ChEMBL approved snapshot, the DRD2 / 5-HT2A activities and UniProt records). A changed
  snapshot is kept beside the old one as `<name>.<sha8>.<ext>`.

Model weights, logs and raw model outputs (Boltz-2 MSAs, CIFs) are never exported, and no file
above 25 MB is written or pushed. The Kaggle scripts read this folder like an attached dataset, so
a fresh notebook computes only what the repository does not hold yet.

Migrating attachments: `python scripts/kaggle_run.py --stage migrate` (add `--dry-run` to list it)
copies what this folder lacks from the attached Datasets (`/kaggle/input/datasets/<user>/<slug>/`)
and notebook outputs (`/kaggle/input/notebooks/<user>/<slug>/cache/...`) into `cache/<backend>/shards/shard_attached/`
and `snapshots/`, with the 25 MB per-file guard; a normal stage run does the same after it finishes.
