# Simulation — Local Pipeline

Runs the two-phase MINeBUGS simulation locally from a list of AGORA2 model IDs:

1. **Preprocessing** (Python) — builds the community metabolic model, exports matrices, runs reference FBA.
2. **MILP Solver** (C++) — combinatorial optimisation on the community model via HiGHS.

---

## Requirements

### Linux (Ubuntu / Debian)

```bash
sudo apt install python3 python3-venv g++ cmake make git
```

For HiGHS *(recommended — avoids building from source)*:

```bash
sudo apt install libhighs-dev
```

> If `libhighs-dev` is not available on your distro, omit it — `run.sh` builds HiGHS automatically from source on first run (requires `git` and internet access).

### macOS

```bash
xcode-select --install          # C++ compiler + make
brew install cmake python3 git
```

For HiGHS *(recommended)*:

```bash
brew install highs
```

> Without `brew install highs`, `run.sh` builds HiGHS automatically from source.

### Summary

| Dependency | Linux | macOS | Notes |
|---|---|---|---|
| Python ≥ 3.10 | `apt install python3 python3-venv` | `brew install python3` | Python deps managed automatically via venv |
| C++17 compiler | `apt install g++` | `xcode-select --install` | GCC ≥ 10 or Clang ≥ 12 |
| CMake ≥ 3.16 | `apt install cmake` | `brew install cmake` | For C++ solver compilation |
| make | `apt install make` | included with Xcode tools | |
| git | `apt install git` | included with Xcode tools | Only needed if HiGHS must be built from source |
| HiGHS | `apt install libhighs-dev` *(optional)* | `brew install highs` *(optional)* | Auto-built from source if missing |

All Python packages (`numpy`, `scipy`, `pandas`, `pydantic`, `requests`) are installed automatically into a local venv by `run.sh`.

---

## First run

On the first `./run.sh` call the script will:

1. Create `source/venv/` and install Python dependencies.
2. Check if the bundled `solver_cpp` binary works on this machine.
3. If not (different OS, architecture, or missing libs) — rebuild it automatically from `source/solver/`.

Subsequent runs skip all setup steps and start immediately.

---

## Input

The pipeline accepts three standard input files plus an optional objectives list, matching the remote worker's interface exactly.

### 1. Models file *(required)*

One AGORA2 model ID per line. Lines starting with `#` are ignored.

```
# models.txt
Akkermansia_muciniphila_ATCC_BAA_835
Bacteroides_thetaiotaomicron_VPI_5482
Faecalibacterium_prausnitzii_A2_165
```

See `input/models/example_models.txt`.

### 2. Diet file *(required)*

One exchange reaction bound per line: `EX_rxn(u)  flux_value`.

```
# diet.txt
EX_glc_D(u)    -10
EX_ala_L(u)    -10
# comments are ignored
```

Reactions must use the `(u)` suffix (AGORA2 lumen compartment). The `(e)` suffix is accepted and translated automatically.
See `input/diet/example_diet.txt`.

### 3. Abundances file *(optional)*

One entry per line: `model_id  value`. Missing models default to `1.0`.

```
# abundances.txt
Akkermansia_muciniphila_ATCC_BAA_835    0.12
Bacteroides_thetaiotaomicron_VPI_5482   0.28
Faecalibacterium_prausnitzii_A2_165     0.35
```

See `input/abundances/example_abundances.txt`.

### 4. Objectives file *(optional)*

One exchange reaction per line. Passed via `--objectives-file` or inline with `--objectives`.

```
# objectives.txt
EX_but(u)    # butyrate
EX_ppa(u)    # propionate
EX_ac(u)     # acetate
```

The `(e)` suffix is accepted and translated to `(u)` automatically.
See `input/objectives/scfa_objectives.txt`.

---

## Usage

```bash
# Minimal — models + diet only (uniform abundances)
./run.sh -m input/models/models.txt -d input/diet/diet.txt

# Full standard input — models + diet + abundances
./run.sh -m input/models/models.txt -d input/diet/diet.txt -a input/abundances/abundances.txt

# With run name and custom output directory
./run.sh -m input/models/models.txt -d input/diet/diet.txt -a input/abundances/abundances.txt \
         -n patient1 -o output/

# From taxa-mapping output (models + abundances extracted automatically)
./run.sh --mapping-csv ../taxa-mapping/output/run_xxx/results/final_mapping.csv \
         -d input/diet/diet.txt

# Keep intermediate preprocessing files for debugging
./run.sh -m input/models/models.txt -d input/diet/diet.txt -a input/abundances/abundances.txt \
         --keep-work

# Optimise specific reactions inline
./run.sh -m input/models/models.txt -d input/diet/diet.txt \
         --objectives EX_but(u) EX_ppa(u) EX_ac(u)

# Optimise reactions from a file
./run.sh -m input/models/models.txt -d input/diet/diet.txt \
         --objectives-file input/objectives/scfa_objectives.txt

# Mix inline + file (duplicates removed automatically)
./run.sh -m input/models/models.txt -d input/diet/diet.txt \
         --objectives EX_but(u) --objectives-file input/objectives/scfa_objectives.txt
```

### All flags

| Flag | Short | Default | Description |
|---|---|---|---|
| `--models` | `-m` | *(required, or `--mapping-csv`)* | Models list file. |
| `--mapping-csv` | — | *(alternative to `--models`)* | taxa-mapping `final_mapping.csv` — models and abundances extracted automatically. |
| `--diet` | `-d` | *(required)* | Diet file. |
| `--abundances` | `-a` | *(none — defaults to 1.0)* | Abundance file. Overrides values from `--mapping-csv`. |
| `--output` | `-o` | `./output` | Base output directory. |
| `--name` | `-n` | *(empty)* | Label appended to the run directory name. |
| `--models-dir` | — | `~/.cache/minebugs/agora` | Directory for AGORA2 `.mat` files. |
| `--objectives` | `-obj` | *(none)* | One or more target reactions inline, e.g. `EX_but(u) EX_ppa(u)`. `(e)` → `(u)` applied automatically. |
| `--objectives-file` | — | *(none)* | File with target reactions (one per line). Combined with `--objectives`; duplicates removed. |
| `--no-download` | — | off | Fail instead of downloading missing models from VMH. |
| `--keep-work` | — | off | Keep intermediate preprocessing directory after completion. |
| `--solver` | — | `highs` | LP solver for preprocessing FBA. |
| `--gr-opt-frac` | — | `0.99` | Growth optimality fraction for reference FBA. |
| `--min-community-growth` | — | `0.8` | Minimum community growth fraction for MILP solver. |
| `--production-floor` | — | `0.8` | Production floor fraction for MILP solver. |
| `--time-limit` | — | `3600` | MILP solver time limit in seconds. |
| `--min-species` | — | `1` | Minimum species count constraint for MILP solver. |

---

## AGORA2 models

Model `.mat` files are downloaded automatically from [VMH](https://vmh.life) on first use and cached in `~/.cache/minebugs/agora/`. To use a custom directory:

```bash
./run.sh -m input/models.txt -d input/diet.txt --models-dir /path/to/agora/
```

---

## Output

Each run writes to `output/run_TIMESTAMP[_NAME]/`:

```
simulation_result.json      # Final result (status, fluxes, objective values)
_work/                      # Intermediate files (deleted unless --keep-work)
  input_config/
    bacteria_list.txt       # Sorted model IDs (identical to remote worker output)
    abundance.txt           # model_id + value for every model
    diet.txt                # Diet with (e)→(u) translation applied
  preprocessing_output/
    lower_upper_bounds/
    per_org/
    community_data/
    reference_flux_values.txt
    reference_meta.json
    timing.json
```

### Result status

| Status | Meaning |
|---|---|
| `COMPLETED` | Solver found a feasible solution. |
| `Infeasible` | No feasible community solution under the given diet/constraints. |
| `Error` | Pipeline crashed — see logs for details. |

---

## Rebuilding the C++ solver manually

```bash
cd source/solver && ./build_pipeline.sh
```

To force a fresh HiGHS build from source:

```bash
cd source/solver && rm -rf highs_local && ./build_pipeline.sh
```
