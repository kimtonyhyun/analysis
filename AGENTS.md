# AGENTS.md

Working rules for AI coding agents in this repository. [CLAUDE.md](CLAUDE.md) imports this file,
so Claude Code follows it too. Human-facing documentation starts at [docs/README.md](docs/README.md).

## Context

- This is a MATLAB codebase for analyzing calcium imaging data. It is mature and used on real data:
  prefer small, targeted fixes over rewrites.
- It should run in current MATLAB (R2026b, on Ubuntu). The compiled MEX files in the repository
  (`*.mexw64`) are for Windows only.
- `analysis-py` is a Python port of this codebase, and both read the same files. A change to an
  on-disk format, or to what a function computes, affects both.

## Workflow

- Discuss the design before implementing anything larger than a small fix. When looking for
  problems, bring the user a list to choose from before changing the code.
- Keep each pull request to one fix or feature. The user reviews and merges every pull request.
- Name branches after the change (e.g. `view-movie-undocked-figure`), not auto-generated names.
- Ask the user before you: rename or remove a function; change a function's inputs, outputs or
  defaults; change an on-disk format; or add a dependency (including a MATLAB toolbox).
- This repository is public. Never commit data files, and leave unpublished plans and results out
  of code, documentation and pull requests. Don't put AI model names in code or pull request text.

## Testing

- There is no automated test suite, and an agent usually can't run MATLAB. Never say that a change
  works unless it was run. Say what wasn't run, and give the user a short check to paste into
  MATLAB, on made-up data where possible (e.g. `view_movie(rand(400, 600, 50, 'single'))`).
- Check MATLAB behavior that depends on the version against the MathWorks documentation and release
  notes, not from memory.
- Figures and interactive tools can only be checked by the user: list what to look at.

## Conventions and gotchas

- Movies are `[height, width, num_frames]`, traces `[num_frames, cell_idx]`, and cell images
  `[height, width, cell_idx]`. Frame ranges are 1-based and inclusive.
- HDF5 movies are in `/Data/Images`. Existing `rec_*.mat` and `class_*.txt` files must stay
  readable. The formats are described in [docs/README.md](docs/README.md) and
  [io/readme.md](io/readme.md).
- Movies may not fit in memory: process them from file to file in chunks, as in
  `image_op/zscore_movie.m`.
- Since R2025a, `figure` opens docked by default. Use `figure('WindowStyle', 'normal')` where the
  code sets the figure's size (e.g. with `truesize`).
- Line endings vary from file to file (LF or CRLF). Keep each file's own, so that diffs show only
  the real change.
- `tensor_toolbox_2.6/` and some files in `utils/` (e.g. `cprintf.m`) are third-party code. Don't
  edit them; ask the user about updating to a newer version instead.
