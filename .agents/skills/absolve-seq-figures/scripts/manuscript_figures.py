"""Compatibility entry point for the historical Figure 3b redraw command."""
from pathlib import Path
from runpy import run_path

if __name__ == "__main__":
    run_path(str(Path(__file__).resolve().parents[4] / "absolve/figure3b.py"), run_name="__main__")
