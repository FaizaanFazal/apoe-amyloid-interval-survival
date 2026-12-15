"""Execute project notebooks with fresh kernels and save private run copies."""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import nbformat
from nbclient import NotebookClient


ROOT = Path(__file__).resolve().parents[1]
SOURCES = ROOT / "notebooks"
EXECUTED = SOURCES / "executed"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("notebooks", nargs="+", type=Path)
    args = parser.parse_args()
    if Path(sys.prefix).resolve() != (ROOT / ".venv").resolve():
        parser.error("Run this script with .venv/bin/python.")

    paths = [(ROOT / path).resolve() for path in args.notebooks]
    for path in paths:
        if path.parent not in (SOURCES, EXECUTED) or not path.is_file() or path.suffix != ".ipynb":
            parser.error(f"Expected a notebook under notebooks/ or notebooks/executed/: {path}")

    EXECUTED.mkdir(mode=0o700, exist_ok=True)
    EXECUTED.chmod(0o700)
    for directory in ("reports", "results/csv", "results/plots"):
        (ROOT / directory).mkdir(parents=True, exist_ok=True)

    for path in paths:
        notebook = nbformat.read(path, as_version=4)
        destination = EXECUTED / path.name
        try:
            NotebookClient(
                notebook,
                timeout=3600,
                kernel_name="apoe-mci-phase1",
                resources={"metadata": {"path": str(ROOT)}},
                record_timing=True,
            ).execute()
        finally:
            with TemporaryDirectory(dir=EXECUTED) as temporary:
                saved = Path(temporary) / path.name
                nbformat.write(notebook, saved)
                saved.replace(destination)
        print(f"Executed and saved: {destination.relative_to(ROOT)}", flush=True)


if __name__ == "__main__":
    main()
