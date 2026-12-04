"""Run raw paired FASTQs through input validation, trimming, tBC assignment,
paired-end CRISPResso2 alignment and four-strategy counting.

Local workers and Slurm arrays execute the same two per-library phases.
The finish stage aggregates the per-target counts and starts reporting.
"""
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from absolve.historical_maxi import configured_reference
from panel_report import manuscript_reads as reads

READ_PHASES = ("prepare", "align")


def run_from_fastqs(args, *, local, workers):
    """CLI entry for both a donor/replicate pair and the full study panel."""
    from panel_report.manuscript_run import prepare_inputs, run_local, submit

    config, library_count = prepare_inputs(args, local=local, workers=workers)
    if local:
        run_local(config, library_count, workers)
    else:
        submit(config)


def run_library_phase(config, phase, index, threads=None):
    cfg = json.loads(config.read_text())
    sample = cfg["libraries"][index]
    cfg["library_profile"] = sample.get("read_profile", "manuscript")
    root = config.parent / "work" / sample["sample_name"]
    if threads is None:
        threads = int(os.getenv("SLURM_CPUS_PER_TASK", "1"))

    if phase == "prepare":
        def verify_and_trim(dest):
            reads.verify_fastq_inputs(sample)
            reads.trim(cfg, sample, dest, threads)

        reads.step(verify_and_trim, root, "trim")
        reads.step(reads.demultiplex, root, "pairs", cfg, root)
    elif phase == "align":
        align_and_count_library(cfg, root, threads)
    else:
        raise ValueError(f"Unknown FASTQ worker phase: {phase}")


def align_and_count_library(cfg, root, threads):
    if cfg["library_profile"] == "historical-wt":
        reads.check_wt_runtime(cfg)
    else:
        reads.checked_version(reads.crispresso_command(cfg) + ["--version"], "2.2.13")
    (root / "targets").mkdir(exist_ok=True)
    targets = reads.table(Path(cfg["reference"]) / "OT_guide_amplicon_seq.csv", ",")
    assigned = json.loads((root / "pairs/pairs.json").read_text())
    if len(targets) != 79 or len({t["OT_name"] for t in targets}) != 79:
        raise ValueError("Expected 79 distinct targets in the reference")
    targets.sort(key=lambda spec: -assigned.get(spec["OT_name"], 0))
    rebuilt = configured_reference(cfg)

    def process(spec):
        align_and_count_target(cfg, root, spec, assigned.get(spec["OT_name"], 0), rebuilt)

    with ThreadPoolExecutor(max_workers=threads) as pool:
        list(pool.map(process, targets))


def align_and_count_target(cfg, root, spec, pair_count, rebuilt):
    target = spec["OT_name"]
    final = root / "targets" / (target + ".json")
    if final.exists():
        cached = json.loads(final.read_text())
        if cached.get("read_profile", "manuscript") != cfg["library_profile"]:
            raise ValueError("Cached counts use a different read profile")
        if cached.get("maxi_reference_sha256") != rebuilt.get("reference_sha256"):
            raise ValueError("Cached counts use a different Maxi reference")
        return
    with TemporaryDirectory(dir=final.parent, prefix=f".{target}-") as tmp:
        work = Path(tmp)
        families = reads.align_and_group_by_pbc(cfg, root, spec, pair_count, work)
        reads.write_strategy_counts(cfg, target, pair_count, families, rebuilt, work, final)
