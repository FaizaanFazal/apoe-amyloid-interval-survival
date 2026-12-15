"""Export selected private notebooks as output-free sources for Git."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import nbformat


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DESTINATION = PROJECT_ROOT / "notebooks"
SOURCE = DESTINATION / "executed"
PATIENT_ID = re.compile(
    r"(?<![A-Za-z0-9])(?:\d{3}_S_\d{4}|OAS[1-4]\d{4})(?![A-Za-z0-9])",
    re.IGNORECASE,
)
NOTEBOOK_NAME = re.compile(r"[0-9]{2}_[a-z0-9]+(?:_[a-z0-9]+)*\.ipynb")


def export(names, *, from_executed=False) -> None:
    origin = SOURCE if from_executed else DESTINATION
    for name in names:
        if not NOTEBOOK_NAME.fullmatch(name):
            raise ValueError(f"Expected a numbered, lowercase snake_case notebook filename: {name}")
        path = origin / name
        notebook = nbformat.read(path, as_version=4)
        for cell in notebook.cells:
            if PATIENT_ID.search(cell.source):
                raise ValueError(f"Participant ID appears in source cells: {path.name}")
            cell.pop("attachments", None)
            cell.metadata = {}
            if cell.cell_type == "code":
                cell.outputs = []
                cell.execution_count = None
        kernel = notebook.metadata.get("kernelspec", {})
        notebook.metadata = {
            "kernelspec": {key: kernel[key] for key in ("display_name", "language", "name") if key in kernel},
            "language_info": {"name": notebook.metadata.get("language_info", {}).get("name", "python")},
        }
        nbformat.validate(notebook)
        nbformat.write(notebook, DESTINATION / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-executed", action="store_true", help="Replace sources with sanitized private copies.")
    parser.add_argument("notebooks", nargs="+", help="Numbered notebook filenames")
    args = parser.parse_args()
    export(args.notebooks, from_executed=args.from_executed)
