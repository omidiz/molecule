# Working on MolCompat

Start at [research/README.md](research/README.md). Read the current stage and
[decisions](research/DECISIONS.md) before choosing work. Write all GitHub content in
English, including documentation, diagram labels, tables, code comments, generated report
text, commit messages, issues and pull requests. Preserve code identifiers, command names
and source data.

- Work on the question chosen for the current stage. Record interpretations and limitations
  separately from observations. A run returning results does not select the next experiment.
- Keep scientific options provisional until the owner decides. Preserve earlier evidence
  when a decision changes. Link the replacement to its predecessor.
- Edit scripts here. Use small offline checks for changes. Follow the existing code and
  test conventions in [CLAUDE.md](CLAUDE.md) when changing the implementation.
- Use [Kaggle](research/KAGGLE.md) for downloads, datasets, model weights, feature extraction,
  fitting and real runs. Read the compact outputs from GitHub here. Keep secrets out of Git.
- [HANDOFF.md](HANDOFF.md) preserves the V1 work. Keep its results reproducible and
  separate from new work.
