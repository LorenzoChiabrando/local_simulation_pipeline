#!/usr/bin/env python3
"""
MINeBUGS Simulation — Local Runner
====================================

Two-phase pipeline:
  1. Preprocessing (Python): community model assembly, matrix export, reference FBA.
  2. Solver (C++): MILP optimisation on the community.

Standard inputs (identical to the remote worker):
  --models      / -m   models list file   (one AGORA2 ID per line)
  --diet        / -d   diet file           (EX_rxn(u)  flux_value  per line)
  --abundances  / -a   abundance file      (model_id   value       per line)  [optional]

Convenience input (taxa-mapping integration):
  --mapping-csv         extracts models + abundances automatically from
                        taxa-mapping final_mapping.csv
"""
import sys
import os
import argparse
import logging
import json
import shutil
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

sys.path.insert(0, str(Path(__file__).resolve().parent))

from preprocessing.pipeline.main import run_preprocessing_pipeline, PreprocessingConfig
from solver.runner import SolverRunner

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)

VMH_BASE_URL = (
    "https://vmh.life/files/reconstructions/AGORA2/version2.01/"
    "mat_files/individual_reconstructions/"
)
DEFAULT_MODELS_CACHE = Path.home() / ".cache" / "minebugs" / "agora"

_SCRIPT_DIR = Path(__file__).resolve().parent
_DEFAULT_SOLVER_BINARY = Path(
    os.environ.get(
        "SOLVER_BINARY_PATH",
        str(_SCRIPT_DIR / "solver" / "pipeline" / "build" / "solver_cpp"),
    )
)

_session = requests.Session()
_session.mount(
    "https://",
    HTTPAdapter(
        max_retries=Retry(total=5, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])
    ),
)


# ---------------------------------------------------------------------------
# Input loading  (mirrors InputAdapter from the remote worker)
# ---------------------------------------------------------------------------

def load_models_file(path: str) -> List[str]:
    """One AGORA2 model ID per line; '#' lines are comments."""
    with open(path) as f:
        return [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]


def load_abundances_file(path: str) -> Dict[str, float]:
    """'model_id  value' per line; '#' lines are comments."""
    result: Dict[str, float] = {}
    with open(path) as f:
        for ln in f:
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 2:
                try:
                    result[parts[0]] = float(parts[1].replace(",", "."))
                except ValueError:
                    logger.warning(f"[ABUND] Skipping malformed line: {s!r}")
    return result


def load_from_mapping_csv(path: str) -> Tuple[List[str], Dict[str, float]]:
    """
    Extracts accepted models and abundances from a taxa-mapping final_mapping.csv.
    Accepted bands: auto-accept, rescued, manual-accept.
    """
    import pandas as pd

    accepted_bands = {"auto-accept", "rescued", "manual-accept"}

    df = pd.read_csv(path)

    if "final_band" in df.columns:
        df = df[df["final_band"].isin(accepted_bands)]
    elif "bands" in df.columns:
        df = df[df["bands"].isin(accepted_bands)]

    if "mat" not in df.columns:
        raise ValueError(
            f"Column 'mat' not found in {path}.\nAvailable columns: {list(df.columns)}"
        )

    models = df["mat"].dropna().str.strip().tolist()

    abundances: Dict[str, float] = {}
    if "abundance" in df.columns:
        for _, row in df.iterrows():
            m = str(row["mat"]).strip() if not pd.isna(row.get("mat")) else None
            a = row.get("abundance")
            if m and pd.notna(a):
                try:
                    abundances[m] = float(a)
                except (ValueError, TypeError):
                    pass

    return models, abundances


# ---------------------------------------------------------------------------
# Intermediate file writers  (identical format to InputAdapter output)
# ---------------------------------------------------------------------------

def write_models_list(models: List[str], path: Path) -> None:
    """Writes bacteria_list.txt: one model ID per line."""
    path.write_text("\n".join(models) + "\n")


def write_abundance_file(models: List[str], abundances: Dict[str, float], path: Path) -> None:
    """
    Writes abundance.txt: 'model_id  value' per line.
    Always written (even when all values are 1.0), matching remote behaviour.
    Missing models default to 1.0.
    """
    with open(path, "w") as f:
        for m in models:
            v = abundances.get(m, 1.0)
            f.write(f"{m} {v}\n")


def write_diet_file(src_path: str, out_path: Path) -> None:
    """
    Copies the diet file applying the (e) → (u) compartment translation,
    identical to InputAdapter._write_diet_file in the remote worker.
    """
    with open(src_path) as fin, open(out_path, "w") as fout:
        for line in fin:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split(None, 1)
            if len(parts) == 2:
                rxn = parts[0].replace("(e)", "(u)")
                fout.write(f"{rxn} {parts[1]}\n")


def load_objectives_file(path: str) -> List[str]:
    """One reaction name per line; '#' lines are comments."""
    with open(path) as f:
        return [ln.strip().replace("(e)", "(u)") for ln in f
                if ln.strip() and not ln.strip().startswith("#")]


def write_scfa_file(reactions: List[str], out_path: Path) -> None:
    """Writes scfa_list.txt: one reaction per line with (e)→(u) translation."""
    out_path.write_text(
        "\n".join(r.replace("(e)", "(u)") for r in reactions) + "\n"
    )


# ---------------------------------------------------------------------------
# Model download  (mirrors worker.py download_required_models)
# ---------------------------------------------------------------------------

def download_required_models(model_ids: List[str], models_dir: Path, no_download: bool) -> None:
    models_dir.mkdir(parents=True, exist_ok=True)
    missing = [m for m in model_ids if not (models_dir / f"{m}.mat").exists()]

    if not missing:
        logger.info(f"All {len(model_ids)} models already in cache.")
        return

    if no_download:
        raise FileNotFoundError(
            f"{len(missing)} models missing in {models_dir} and --no-download is set.\n"
            f"Missing (first 5): {missing[:5]}"
        )

    logger.info(f"Downloading {len(missing)}/{len(model_ids)} missing models from VMH...")

    for model_id in missing:
        target = models_dir / f"{model_id}.mat"
        tmp    = models_dir / f"{model_id}.mat.tmp"
        url    = f"{VMH_BASE_URL}{model_id}.mat"
        logger.info(f"  -> {model_id}")

        try:
            r = _session.get(url, stream=True, timeout=60)
            r.raise_for_status()
            with open(tmp, "wb") as f:
                for chunk in r.iter_content(chunk_size=8192):
                    f.write(chunk)
            tmp.rename(target)
        except Exception as e:
            if tmp.exists():
                tmp.unlink()
            raise RuntimeError(f"Failed to download {model_id}: {e}") from e


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

def run_simulation(args) -> None:
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    run_name  = f"run_{timestamp}_{args.name}" if args.name else f"run_{timestamp}"
    run_dir   = Path(args.output) / run_name
    work_dir  = run_dir / "_work"
    work_dir.mkdir(parents=True, exist_ok=True)

    _banner(f"MINeBUGS Simulation — Local  |  {run_name}")

    # ── Load models + abundances ──────────────────────────────────────────────
    if args.mapping_csv:
        logger.info(f"[INPUT] Source: taxa-mapping CSV  →  {args.mapping_csv}")
        models, csv_abundances = load_from_mapping_csv(args.mapping_csv)
    else:
        logger.info(f"[INPUT] Models : {args.models}")
        models = load_models_file(args.models)
        csv_abundances = {}

    if not models:
        logger.error("No models loaded — check your input file.")
        sys.exit(1)

    # Explicit --abundances file overrides any CSV-derived abundances
    if args.abundances:
        logger.info(f"[INPUT] Abundances : {args.abundances}")
        abundances = load_abundances_file(args.abundances)
    else:
        abundances = csv_abundances
        if not abundances:
            logger.info("[INPUT] Abundances : not provided — defaulting to 1.0 for all models")

    logger.info(f"[INPUT] Diet  : {args.diet}")
    logger.info(f"[INPUT] Models loaded: {len(models)}")

    # ── Sort alphabetically (deterministic community matrix) ─────────────────
    # Mirrors InputAdapter: combined = sorted(zip(raw_models, raw_abundances))
    models = sorted(models)

    # ── Write intermediate input files (identical to InputAdapter output) ─────
    config_dir = work_dir / "input_config"
    config_dir.mkdir(exist_ok=True)

    bacteria_list = config_dir / "bacteria_list.txt"
    abundance_txt = config_dir / "abundance.txt"
    diet_txt      = config_dir / "diet.txt"

    write_models_list(models, bacteria_list)
    write_abundance_file(models, abundances, abundance_txt)   # always written
    write_diet_file(args.diet, diet_txt)

    logger.info(f"[PREP] bacteria_list.txt  →  {len(models)} models")
    logger.info(f"[PREP] abundance.txt      →  written (missing entries default to 1.0)")
    logger.info(f"[PREP] diet.txt           →  written (compartment (e)→(u) applied)")

    # ── Objectives (SCFA / target reactions) ─────────────────────────────────
    objectives: List[str] = []
    if args.objectives:
        objectives.extend(r.replace("(e)", "(u)") for r in args.objectives)
    if args.objectives_file:
        objectives.extend(load_objectives_file(args.objectives_file))
    # deduplicate preserving order
    seen: set = set()
    objectives = [r for r in objectives if not (r in seen or seen.add(r))]

    scfa_file_arg: str | None = None
    if objectives:
        scfa_txt = config_dir / "scfa_list.txt"
        write_scfa_file(objectives, scfa_txt)
        scfa_file_arg = str(scfa_txt)
        logger.info(f"[PREP] scfa_list.txt       →  {len(objectives)} target reaction(s): {', '.join(objectives)}")
    else:
        logger.info("[PREP] scfa_list.txt       →  not set (no target reactions specified)")

    # ── Phase 0: model cache ──────────────────────────────────────────────────
    _phase("0/2 — Model cache check")
    models_dir = Path(args.models_dir)
    download_required_models(models, models_dir, no_download=args.no_download)

    # ── Phase 1: preprocessing ────────────────────────────────────────────────
    preprocessing_out = work_dir / "preprocessing_output"
    result_file       = run_dir  / "simulation_result.json"

    pipeline_cfg = PreprocessingConfig(
        models_list    = str(bacteria_list),
        models_dir     = str(models_dir),
        output         = str(preprocessing_out),
        diet           = str(diet_txt),
        abundance_file = str(abundance_txt),
        final_report_path = str(result_file),
        timing         = True,
        gr_opt_frac    = args.gr_opt_frac,
        solver         = args.solver,
        scfa_file      = scfa_file_arg,
        compute_reference = True,
        per_org           = True,
        community_data    = True,
    )

    _phase("1/2 — Preprocessing")
    if not run_preprocessing_pipeline(pipeline_cfg):
        logger.error("Preprocessing failed — see above for details.")
        sys.exit(1)

    # ── Phase 2: C++ MILP solver ──────────────────────────────────────────────
    solver_binary = Path(os.environ.get("SOLVER_BINARY_PATH", str(_DEFAULT_SOLVER_BINARY)))

    if not solver_binary.exists():
        logger.error(f"Solver binary not found: {solver_binary}")
        logger.error("Rebuild with: cd source/solver && ./build_pipeline.sh")
        sys.exit(1)

    _phase("2/2 — C++ MILP Solver")

    SolverRunner(binary_path=str(solver_binary)).run_solver(
        input_dir   = preprocessing_out,
        output_file = result_file,
        config = {
            "min_community_growth": args.min_community_growth,
            "production_floor":     args.production_floor,
            "time_limit":           args.time_limit,
            "min_species":          args.min_species,
        },
    )

    # ── Cleanup ───────────────────────────────────────────────────────────────
    if not args.keep_work:
        shutil.rmtree(work_dir)

    # ── Summary ───────────────────────────────────────────────────────────────
    _banner("Done")
    if result_file.exists():
        result = json.loads(result_file.read_text())
        status = result.get("status", "unknown")
        logger.info(f"  Status : {status}")
        logger.info(f"  Result : {result_file}")
        if status not in ("COMPLETED", "ok", "optimal"):
            sys.exit(1)
    else:
        logger.error(f"Result file not found: {result_file}")
        sys.exit(1)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _banner(text: str) -> None:
    logger.info("=" * 55)
    logger.info(f"  {text}")
    logger.info("=" * 55)


def _phase(text: str) -> None:
    logger.info(f"--- {text} ---")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="MINeBUGS Simulation — Local Runner",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Standard usage (three input files):
  ./run.sh -m input/models/models.txt -d input/diet/diet.txt
  ./run.sh -m input/models/models.txt -d input/diet/diet.txt -a input/abundances/abundances.txt

From taxa-mapping output (models + abundances extracted automatically):
  ./run.sh --mapping-csv ../taxa-mapping/output/run_xxx/results/final_mapping.csv \\
           -d input/diet/diet.txt

With a run name and custom output:
  ./run.sh -m input/models/models.txt -d input/diet/diet.txt -a input/abundances/abundances.txt \\
           -n patient1 -o output/
        """,
    )

    # ── Three standard inputs ─────────────────────────────────────────────────
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument(
        "--models", "-m",
        help="Models list file (one AGORA2 model ID per line).",
    )
    src.add_argument(
        "--mapping-csv",
        help="taxa-mapping final_mapping.csv — models and abundances extracted automatically.",
    )

    parser.add_argument(
        "--diet", "-d", required=True,
        help="Diet file ('EX_rxn(u)  flux_value' per line; (e) compartment translated automatically).",
    )
    parser.add_argument(
        "--abundances", "-a", default=None,
        help="Abundance file ('model_id  value' per line). Optional — defaults to 1.0 per model.",
    )

    # ── Run options ───────────────────────────────────────────────────────────
    parser.add_argument("--output", "-o", default="./output",
                        help="Base output directory (default: ./output).")
    parser.add_argument("--name", "-n", default="",
                        help="Label appended to the run directory name.")
    parser.add_argument(
        "--models-dir",
        default=str(DEFAULT_MODELS_CACHE),
        help=f"Directory for AGORA2 .mat files (default: {DEFAULT_MODELS_CACHE}).",
    )
    parser.add_argument(
        "--objectives", "-obj",
        nargs="+", metavar="REACTION", default=None,
        help="Target reaction(s) to optimise, e.g. --objectives EX_but(u) EX_ppa(u). "
             "(e) compartment translated to (u) automatically.",
    )
    parser.add_argument(
        "--objectives-file",
        default=None,
        help="File with target reaction names (one per line). "
             "Combined with --objectives; duplicates are removed.",
    )
    parser.add_argument("--no-download", action="store_true",
                        help="Fail if models are missing instead of downloading from VMH.")
    parser.add_argument("--keep-work", action="store_true",
                        help="Keep intermediate work directory after completion.")

    # ── Solver parameters ─────────────────────────────────────────────────────
    sp = parser.add_argument_group("Solver / optimisation parameters")
    sp.add_argument("--solver", default="highs",
                    choices=["highs", "revised simplex", "interior-point"],
                    help="LP solver for preprocessing FBA (default: highs).")
    sp.add_argument("--gr-opt-frac", type=float, default=0.99,
                    help="Growth optimality fraction for reference FBA (default: 0.99).")
    sp.add_argument("--min-community-growth", type=float, default=0.8,
                    help="Min community growth fraction for MILP solver (default: 0.8).")
    sp.add_argument("--production-floor", type=float, default=0.8,
                    help="Production floor fraction for MILP solver (default: 0.8).")
    sp.add_argument("--time-limit", type=float, default=3600.0,
                    help="MILP solver time limit in seconds (default: 3600).")
    sp.add_argument("--min-species", type=int, default=1,
                    help="Minimum species count constraint for MILP solver (default: 1).")

    run_simulation(parser.parse_args())
