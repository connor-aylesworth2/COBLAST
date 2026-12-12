# CLAUDE.md — COBLAST+

COBLAST+ is a local-only Flask front end for NCBI BLAST+ (MSc dissertation project, now ongoing).
Repo: `connor-aylesworth2/COBLAST`, single branch `main`. GitHub is the only source of truth:
the same code is worked on from a Windows laptop, a desktop and a cloud sandbox.

## Layout

- `run_COBLAST.py` — launcher: finds BLAST+, builds `./.venv`, installs `requirements.txt`, runs `smoke_test.py`, starts Flask.
- `app.py` — Flask app (routes, batch/eToL logic). Bound to `127.0.0.1` only.
- `config.py` — all paths and settings; env-var driven (see below).
- `blast_runner.py` — subprocess wrapper around an allowlist of BLAST+ programs; validates FASTA with Biopython and parses `-outfmt 6` tabular output (`BLAST_OUTFMT`). `enforce_local_blast_only` rejects `-remote`, so keep it that way.
- `database_registry.py` (SQLite registry), `result_store.py` (saved results), `sra_workflow.py`, `assembler.py` (CAP3), `contig_id.py`, `etol_*.py`, `apoe_summary.py`, `human_filter.py`.
- `templates/`, `static/` — UI. `tests/` — pytest suite plus one Node test.
- `data/` — probe FASTAs and validation truth tables used by tests. `sample_data/` — toy FASTAs.
- `scripts/` — figure/plotting and helper scripts (need matplotlib, numpy, pandas; not in requirements).
- `build_standalone_exe.py` — PyInstaller Windows build. The `.exe` ships via GitHub Releases, never the repo.

## Setup (any machine)

Requirements: Python 3.11+ (CI uses 3.12), NCBI BLAST+ (CI pins 2.17.0), git. CAP3 is optional (SRA assembly only).

```bash
git clone https://github.com/connor-aylesworth2/COBLAST.git
cd COBLAST
python -m venv .venv
# Windows: .venv\Scripts\activate    macOS/Linux: source .venv/bin/activate
python -m pip install -r requirements-dev.txt
```

Always use a venv. On Debian/Ubuntu the system pip refuses to install Flask.
`run_COBLAST.py` also creates and uses `./.venv` by itself. `.venv/` is gitignored.

### BLAST+ per OS

BLAST+ is found from `BLAST_BIN`, then a bundled `blast/bin`, then
`C:\Program Files\NCBI\blast-2.17.0+\bin`. **It does not search PATH.** If none of
those exist, the app downloads a portable BLAST+ into the data folder, so on
macOS, Linux and the cloud always set `BLAST_BIN`.

- **Windows:** use the NCBI installer, or set `BLAST_BIN` (PowerShell: `$env:BLAST_BIN = 'C:\Tools\ncbi-blast-2.17.0+\bin'`).
- **macOS:** `brew install blast`, then `export BLAST_BIN="$(brew --prefix)/bin"`.
- **Linux / cloud:** `sudo apt-get install -y ncbi-blast+`, then `export BLAST_BIN=/usr/bin`. Ubuntu ships 2.12. For CI's 2.17, use the NCBI tarball the way `.github/workflows/ci.yml` does.

Put `BLAST_BIN` (and any other machine-specific values) in your shell profile, never in the repo.

## Environment variables

| Variable | Purpose |
|---|---|
| `BLAST_BIN` | BLAST+ `bin` directory |
| `COBLAST_DATA_DIR` | Data folder for this session (overrides the saved choice) |
| `CAP3_BIN` | CAP3 directory (optional) |
| `BLAST_FLASK_PORT` | Port (default 5000; the launcher picks the next free one if taken) |
| `COBLAST_SRA_READS_DIR`, `COBLAST_SRA_DIR`, `SRA_DATA_DIR` | Where SRA reads/projects are looked up |

## Data: `COBLAST_data` vs `instance/`

The app writes everything it builds to one data folder:
`database_registry.sqlite`, `databases/`, `results/`, `batch_results/`, `sra/`, `tmp/`, `tools/`.

The folder is chosen in this order:
1. `COBLAST_DATA_DIR`
2. The saved pointer `COBLAST/settings.json`, which lives under `%LOCALAPPDATA%` on Windows, `~/Library/Application Support` on macOS, or `$XDG_DATA_HOME` / `~/.local/share` on Linux. `--data-dir` and the Settings page write it.
3. Source runs: `./instance/`. Frozen `.exe`: `%LOCALAPPDATA%\COBLAST_data`.

The data folder is **per machine and never synced through git**. That covers the registry, BLAST databases, SRA runs and results. Rebuild databases on each machine from their FASTA, or register existing ones on the Databases page. The path must have no spaces, because BLAST+ can't build databases under spaced paths. Tests use toy data and temp dirs, so they don't depend on any machine's data.

Never commit data, BLAST index files, results, patient/SRA reads, the `.exe` or `.env`. `.gitignore` already covers these, so don't weaken it.

## Run

```bash
python run_COBLAST.py --blast-bin "$BLAST_BIN"   # full launcher, opens http://127.0.0.1:5000
python run_COBLAST.py --check-only               # setup + smoke test, no server
python run_COBLAST.py --no-browser --port 5050   # headless / cloud
python app.py                                    # Flask only (deps already installed)
```

Useful flags: `--skip-install`, `--skip-smoke`, `--data-dir <path>`, `--pick-data-dir`, `--self-check`.
Never bind to `0.0.0.0`. Local-only is a design requirement, since clinical sequences must not leave the machine.

## Tests

Run all of these before pushing. CI (`.github/workflows/ci.yml`) runs the first two on every push and PR to `main`.

```bash
python -m pytest -ra                     # full suite (pytest.ini sets pythonpath and testpaths)
python tests/test_spike_in_control.py    # required BLAST+ spike-in validation
node tests/test_etol_pie_stats.js        # JS stats check (not in CI)
python smoke_test.py                     # toy DBs through blastn/blastp/blastx/tblastn
```

Expected: everything passes. `test_data_dir_prompt.py` skips without tkinter (headless/cloud), which is fine.
New behaviour needs a test. Don't skip, xfail or loosen a test to get green.

## Working across laptop, desktop and cloud

1. **Start:** `git switch main && git pull --ff-only`. If `git status` shows local changes or `git log origin/main..` shows unpushed commits, deal with them first.
2. **Work on a branch:** `git switch -c <type>/<short-name>` (e.g. `fix/blast-path-lookup`, `feat/settings-ui`).
3. **Test** (above), then commit in small, descriptive commits.
4. **Push before leaving the machine:** `git push -u origin <branch>`, even for unfinished work. Unpushed work on one machine is invisible to the others.
5. **Merge** through a PR into `main` so CI runs. Delete the branch after merging.
6. **On the next machine:** `git fetch && git switch <branch>` to continue, or pull `main` if it was merged.

Releases: tag `vX.Y.Z` on `main` and attach the built `COBLAST.exe` to the GitHub Release.

## Conventions

- Python 3.11+, standard library first. Runtime deps stay in `requirements.txt` (Flask, Biopython). Dev/build deps go in `requirements-dev.txt`.
- All paths go through `config.py` (`runtime_data_dir()`, `blast_exe()`, etc.). Never hardcode machine paths in code or scripts.
- BLAST+ output is custom `-outfmt 6` tabular (fields in `OUTFMT6_FIELDS`). Input and run problems raise `ValueError`/`RuntimeError`; keep messages plain enough for a clinician to act on.
- The UI is for non-programmer clinicians: plain-language controls, with advanced BLAST parameters kept separate.
- The README is user-facing (Windows tester first). Keep developer setup here.
