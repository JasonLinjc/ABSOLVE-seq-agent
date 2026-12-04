import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import call, patch

import paired
from absolve.fastq_workflow import run_library_phase
from panel_report import manuscript_reads, manuscript_run


class LocalExecutionTest(unittest.TestCase):
    def test_prepare_checks_both_mates_and_assigns_only_after_trimming(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = root / "run.json"
            sample = {"sample_name": "test"}
            for mate in ("r1", "r2"):
                path = root / mate
                path.write_bytes(mate.encode())
                sample[mate] = str(path)
                sample["sha256_" + mate] = manuscript_reads.digest(path)
            config.write_text(json.dumps({"libraries": [sample]}))
            (root / "r2").write_bytes(b"damaged")
            work = root / "work/test"

            def assign(cfg, sample_root, dest):
                self.assertTrue((sample_root / "trim").is_dir())
                self.assertEqual(cfg["library_profile"], "manuscript")

            with patch.object(manuscript_reads, "trim") as trim, \
                    patch.object(manuscript_reads, "demultiplex", side_effect=assign) as split:
                with self.assertRaisesRegex(ValueError, "Input checksum mismatch"):
                    run_library_phase(config, "prepare", 0, threads=1)
                trim.assert_not_called()
                split.assert_not_called()
                self.assertFalse((work / "trim").exists())
                (root / "r2").write_bytes(b"r2")
                run_library_phase(config, "prepare", 0, threads=1)
                run_library_phase(config, "prepare", 0, threads=1)
                trim.assert_called_once()
                split.assert_called_once()
                self.assertTrue((work / "pairs").is_dir())

    def run_pair(self, *args):
        argv = ["paired.py", "--donor", "D3734", "--replicate", "T1", *args]
        with patch.object(sys, "argv", argv), patch("absolve.fastq_workflow.run_from_fastqs") as start:
            paired.main()
        return start.call_args.kwargs

    def test_default_pair_uses_uniform_reads_and_published_annotation(self):
        argv = ["paired.py", "--donor", "D3734", "--replicate", "T1", "--executor", "local"]
        with patch.object(sys, "argv", argv), patch("absolve.fastq_workflow.run_from_fastqs") as start:
            paired.main()
        args = start.call_args.args[0]
        self.assertEqual((args.read_mode, args.maxi_method, args.maxi_reference),
                         ("manuscript", "manuscript", None))
        self.assertEqual(start.call_args.kwargs, {"local": True, "workers": 1})

    def test_slurm_wrapper_dispatches_paired_runs_to_host(self):
        checkout = Path(paired.__file__).resolve().parent
        env = {**os.environ, "SLURM_SUBMIT_DIR": str(checkout), "ABSOLVE_HOST_PYTHON": "/bin/echo",
               "ABSOLVE_IMAGE": "/unused-report-runtime.sif"}
        for mode in ([], ["--read-mode", "manuscript"], ["--read-mode=historical"]):
            with self.subTest(mode=mode):
                args = [*mode, "--list"]
                output = subprocess.check_output(["bash", str(checkout / "paired.sbatch"), *args],
                                                 env=env, text=True)
                self.assertEqual(output.rstrip(), " ".join(["-u", str(checkout / "paired.py"), *args]))

    def test_auto_uses_local_workers_without_slurm(self):
        with patch.dict(os.environ, {}, clear=True), patch("absolve.settings.shutil.which", return_value=None):
            self.assertEqual(self.run_pair("--threads", "2"), {"local": True, "workers": 2})

    def test_existing_allocation_and_local_override(self):
        with patch.dict(os.environ, {"SLURM_JOB_ID": "55", "SLURM_CPUS_PER_TASK": "8"}):
            self.assertEqual(self.run_pair(), {"local": False, "workers": 8})
            self.assertEqual(self.run_pair("--executor", "local"), {"local": True, "workers": 1})

    def test_login_node_dispatches_default_pair_to_slurm(self):
        with patch.dict(os.environ, {}, clear=True), patch("absolve.settings.shutil.which", return_value="/bin/sbatch"):
            self.assertEqual(self.run_pair(), {"local": False, "workers": 1})

    def test_removed_mode_is_rejected_before_processing_inputs(self):
        root = Path(paired.__file__).resolve().parent
        env = {**os.environ, "ABSOLVE_HOST_PYTHON": sys.executable, "SLURM_SUBMIT_DIR": str(root)}
        for prefix in ([sys.executable, str(root / "paired.py")], ["bash", str(root / "paired.sbatch")]):
            result = subprocess.run([*prefix, "--read-mode", "fast"], env=env, capture_output=True, text=True)
            self.assertEqual(result.returncode, 2)
            self.assertIn("invalid choice", result.stderr)
            self.assertIn("historical", result.stderr)

    def test_manuscript_panel_uses_same_local_stages(self):
        with patch.dict(os.environ, {}, clear=True), patch("absolve.settings.shutil.which", return_value=None), \
                patch.object(sys, "argv", ["paired.py", "--manuscript-panel", "--read-mode", "manuscript", "--threads", "3"]), \
                patch("absolve.fastq_workflow.run_from_fastqs") as start:
            paired.main()
        self.assertEqual(start.call_args.kwargs, {"local": True, "workers": 3})
        config = Path("/test/run.json")
        with patch("absolve.fastq_workflow.run_library_phase") as worker, patch.object(manuscript_run, "finish") as finish:
            manuscript_run.run_local(config, 26, 3)
        self.assertEqual(worker.call_args_list, [
            call(config, stage, i, threads=3) for stage in ("prepare", "align") for i in range(26)])
        finish.assert_called_once_with(config)

    def test_worker_failure_stops_before_aggregation(self):
        with patch("absolve.fastq_workflow.run_library_phase", side_effect=RuntimeError("failed")), \
                patch.object(manuscript_run, "finish") as finish, self.assertRaises(RuntimeError):
            manuscript_run.run_local(Path("run.json"), 2, 1)
        finish.assert_not_called()

    def test_historical_native_and_image_commands(self):
        self.assertEqual(manuscript_reads.crispresso_command({"crispresso": "/native/CRISPResso"}),
                         ["/native/CRISPResso"])
        self.assertEqual(manuscript_reads.crispresso_command({"image": "historic.sif"}, Path("/reads")),
                         ["apptainer", "exec", "--cleanenv", "--bind", "/reads", "historic.sif", "CRISPResso"])
