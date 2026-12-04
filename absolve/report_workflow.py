"""Run the post-fit reporting stages in the configured analysis environment."""
import argparse
from pathlib import Path
import subprocess
import sys

from absolve.settings import ROOT


def complete_report(folder, mode, *, panel=False, run_config=None, image=None):
    """Execute the reporting workflow in the caller's staging directory."""
    folder = folder.resolve()
    args = ["-m", "absolve.report_workflow", str(folder), "--mode", mode]
    if panel:
        args.append("--panel")
    if run_config:
        args.extend(["--run-config", run_config])
    if image:
        command = ["apptainer", "exec", "--cleanenv", "--bind", f"{ROOT},{folder}",
                   "--pwd", str(ROOT), image, "python", *args]
    else:
        command = [sys.executable, *args]
    subprocess.run(command, cwd=ROOT, check=True)


def run_stages(folder, mode, *, panel=False, run_config=None):
    # These dependencies are installed in the analysis runtime, including on image-backed runs.
    from absolve.analysis_report import write_report
    from absolve.power_analysis import calculate
    from absolve.result_figures import render
    from verify_results import verify_power

    for name in ("power_estimates.tsv", "power_provenance.json", "figures", "report.md"):
        if (folder / name).exists():
            raise FileExistsError(folder / name)
    calculate(folder, panel)
    render(folder, panel)
    write_report(folder, mode, panel=panel, run_config=run_config)
    verify_power(folder)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--mode", required=True)
    parser.add_argument("--panel", action="store_true")
    parser.add_argument("--run-config")
    args = parser.parse_args()
    run_stages(args.folder, args.mode, panel=args.panel, run_config=args.run_config)
