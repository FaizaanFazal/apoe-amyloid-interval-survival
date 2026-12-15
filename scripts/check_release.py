"""Check the Git index or commit history before sharing project source files."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
PUBLIC_PATH = re.compile(
    r"(?:\.gitignore|README\.md|requirements\.txt|"
    r"code/[0-9]{2}_[a-z0-9]+(?:_[a-z0-9]+)*\.py|"
    r"scripts/[a-z][a-z0-9]*(?:_[a-z0-9]+)*\.py|"
    r"notebooks/[0-9]{2}_[a-z0-9]+(?:_[a-z0-9]+)*\.ipynb)"
)
SENSITIVE = re.compile(
    r"(?<![A-Za-z0-9])(?:\d{3}_S_\d{4}|OAS[1-4]\d{4})(?![A-Za-z0-9])"
    r"|-----BEGIN [A-Z ]*PRIVATE KEY-----"
    r"|\b(?:gh[pousr]_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}"
    r"|AKIA[A-Z0-9]{16}|sk-(?:proj-)?[A-Za-z0-9]{24,})\b"
    r"|(?:^|[\s\"'=])/(?:home|media|mnt|Users)/[^\s/\"]+/"
    r"|data:(?:image|application)/[^,]+;base64,",
    re.IGNORECASE | re.MULTILINE,
)


def git(*args):
    return subprocess.check_output(
        ["git", "--no-replace-objects", *args], cwd=ROOT
    ).decode("utf-8")


def snapshot(commit):
    if commit is None:
        entries = git("ls-files", "--stage", "-z")
        index = True
    else:
        entries = git("ls-tree", "-r", "-z", commit)
        index = False

    files = {}
    for entry in entries.split("\0")[:-1]:
        attributes, path = entry.split("\t", 1)
        mode, field, value = attributes.split()
        if index and value != "0":
            raise ValueError("Resolve index conflicts before checking the release.")
        files[path] = (mode, field if index else value)
    return files


def check_notebook(content):
    notebook = json.loads(content)
    if notebook.get("nbformat") != 4 or not isinstance(notebook.get("cells"), list):
        raise ValueError("Expected a version 4 Jupyter notebook.")
    if set(notebook) - {"nbformat", "nbformat_minor", "metadata", "cells"}:
        raise ValueError("Unexpected notebook fields.")
    metadata = notebook.get("metadata", {})
    if (
        set(metadata) - {"language_info", "kernelspec"}
        or set(metadata.get("language_info", {})) - {"name"}
        or set(metadata.get("kernelspec", {})) - {"display_name", "language", "name"}
    ):
        raise ValueError("Notebook has extra metadata. Sanitize it before sharing.")
    for index, cell in enumerate(notebook["cells"], start=1):
        if cell.get("outputs") or cell.get("execution_count") is not None:
            raise ValueError(f"Cell {index} contains saved output or an execution count.")
        if cell.get("attachments") or cell.get("metadata"):
            raise ValueError(f"Cell {index} contains an attachment or metadata.")
        fields = {"cell_type", "id", "metadata", "source"}
        if cell.get("cell_type") == "code":
            fields.update({"execution_count", "outputs"})
        if set(cell) - fields or cell.get("cell_type") not in {"code", "markdown", "raw"}:
            raise ValueError(f"Cell {index} contains unexpected fields or has an invalid type.")


def check_snapshot(commit, inspected):
    files = snapshot(commit)
    content = git("cat-file", "blob", files[".gitignore"][1]) if ".gitignore" in files else ""
    allowed = {line[2:] for line in content.splitlines() if line.startswith("!/")}
    if not allowed:
        raise ValueError("Missing explicit source allowlist in .gitignore.")
    for path, (mode, blob) in files.items():
        if not PUBLIC_PATH.fullmatch(path) or path not in allowed:
            safe_path = SENSITIVE.sub("[redacted]", path)
            raise ValueError(f"File outside the source allowlist: {safe_path}")
        if mode not in {"100644", "100755"}:
            raise ValueError(f"Expected a regular file: {path}")
        if (path, blob) in inspected:
            continue
        try:
            source = git("cat-file", "blob", blob)
            if path.endswith(".ipynb"):
                check_notebook(source)
            if SENSITIVE.search(source):
                raise ValueError("Possible participant ID, credential, local path, or embedded file.")
        except (ValueError, TypeError, AttributeError) as error:
            raise ValueError(f"{path}: {error}") from None
        inspected.add((path, blob))
    return len(files)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--index", action="store_true", help="Check the staged tree.")
    mode.add_argument("--ref", help="Check every commit reachable from this Git ref.")
    mode.add_argument("--pre-push", action="store_true", help="Check the refs passed by Git.")
    args = parser.parse_args()
    try:
        inspected = set()
        if args.index:
            count = check_snapshot(None, inspected)
            print(f"Release check passed for the index ({count} files).")
            return 0

        refs = [args.ref] if args.ref else []
        if args.pre_push:
            for line in sys.stdin:
                _, local, _, _ = line.split()
                if local.strip("0"):
                    refs.append(local)
        if not refs:
            return 0

        tips = [git("rev-parse", "--verify", "--end-of-options", f"{ref}^{{commit}}").strip()
                for ref in refs]
        commits = git("rev-list", *tips).splitlines()
        for commit in commits:
            check_snapshot(commit, inspected)
        print(f"Release check passed ({len(commits)} commits, {len(inspected)} file versions).")
        return 0
    except (ValueError, subprocess.CalledProcessError) as error:
        print(f"Release check failed: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
