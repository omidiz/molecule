# data/

Local, untracked data lives here (everything except this file is git-ignored).

- **Locally:** put files in this directory, or point `MOLCOMPAT_DATA_DIR` elsewhere.
- **On Kaggle:** attach the data as a Kaggle Dataset; it appears under `/kaggle/input/<dataset>`
  and `molcompat.runtime.data_dir()` resolves there automatically.

Never commit datasets or model weights. Keep any test fixtures tiny and under `tests/data/`.
