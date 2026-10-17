# Paper companion material

This folder preserves the code, experimental results, and plots collected before the reproducibility refactor.

The tag `pre-refactor-snapshot-2026-10-17` identifies the repository state before these files were reorganised. It includes additional uncertainty plotting work; it is not claimed to be the exact publication-time version.

## Contents

- `src/`: preserved source code, model rules, and supporting files.
- `experiments_*/`: saved experimental results.
- `plots/`: saved figures.
- `README.md`: original instructions.
- `requirements.txt`: original dependency list.

Original paths are retained beneath this folder. The original workflow assumes execution from `paper/src/`.

The dependency list is incomplete. Some symbolic links point to files in the original author's MØD installation and may not resolve on another computer.

Keep this material unchanged during refactoring. Develop the maintained implementation in the repository's top-level `src/`.
Run historical experiments in a separate copy to avoid modifying the archive.