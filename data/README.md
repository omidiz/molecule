# data/

Local, untracked data lives here (everything except this file is git-ignored).

- **Locally:** raw downloads are cached in `data/raw/` automatically. Override the locations with
  `MOLCOMPAT_DATA_DIR` / `MOLCOMPAT_CACHE_DIR`.
- **On Kaggle:** with Internet off, attach the raw files as a Kaggle Dataset (they appear under
  `/kaggle/input/<dataset>/`); `molcompat.data` finds them there by file name. Downloads go to
  `/kaggle/working/cache` (`/kaggle/input` is read-only).

Raw files the loaders look for: `clintox.csv.gz`, `chembl_approved_small_molecules.json`,
`human_gem_v2.1.1_metabolites.tsv`. Never commit datasets or model weights; keep test fixtures
tiny and under `tests/data/`.
