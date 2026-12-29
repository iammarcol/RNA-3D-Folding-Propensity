#!/usr/bin/env python3
"""Create missing Hugo family pages and rebuild the client-side family index.

Run from the Hugo project root:
    python3 sync_rfam_families.py --expect 4197
    python3 sync_rfam_families.py --expect 4197 --apply

Requires PyYAML. Existing Markdown and PDB files are never modified.
The JSON index is derived from existing front matter and actual family files.
"""
import argparse
import json
import re
import shutil
import sys
import tempfile
from pathlib import Path

try:
    import yaml
except ImportError:
    raise SystemExit("Install PyYAML first: python3 -m pip install pyyaml")

RFAM = re.compile(r"RF\d{5}")
ARCHIVE = re.compile(r"(RF\d{5})\.pdb\.gz")
METADATA_KEYS = ("pdb_id", "in_pdb", "three_dfp", "ptm", "tm_similarity", "length")


def read_front_matter(path):
    text = path.read_text(encoding="utf-8-sig")
    lines = text.splitlines()
    if lines and lines[0].strip() == "---":
        end = next((i for i in range(1, len(lines)) if lines[i].strip() in {"---", "..."}), None)
        if end is None:
            raise ValueError(f"{path}: missing closing YAML delimiter")
        data = yaml.safe_load("\n".join(lines[1:end]))
    elif text.lstrip().startswith("{"):
        data, _ = json.JSONDecoder().raw_decode(text.lstrip())
    else:
        raise ValueError(f"{path}: expected YAML or JSON front matter")
    if not isinstance(data, dict):
        raise ValueError(f"{path}: front matter is not a mapping")
    return data


def discover_archives(directory):
    if not directory.is_dir():
        raise ValueError(f"Missing directory: {directory}")
    families = set()
    for path in directory.iterdir():
        match = ARCHIVE.fullmatch(path.name)
        if match and path.is_file():
            if path.stat().st_size == 0:
                raise ValueError(f"Empty PDB archive: {path}")
            families.add(match.group(1))
    if not families:
        raise ValueError(f"No RFxxxxx.pdb.gz files in {directory}")
    return families


def discover_pages(directory):
    pages = {}
    for path in sorted(directory.rglob("*.md")):
        if path.name == "_index.md":
            continue
        data = read_front_matter(path)
        family = data.get("rfam_id")
        if not isinstance(family, str) or not RFAM.fullmatch(family):
            raise ValueError(f"{path}: missing or invalid rfam_id")
        if family in pages:
            raise ValueError(f"Duplicate family page {family}: {pages[family][0]} and {path}")
        pages[family] = (path, data)
    return pages


def new_front_matter(family):
    # No predicted scores, reference identifier or length are inferred.
    return {
        "title": family,
        "rfam_id": family,
        "pdb_file": f"/pdb/{family}.pdb.gz",
        "url": f"/models/{family}/",
    }


def index_row(family, data):
    if data.get("draft") is True:
        raise ValueError(f"{family}: family page is marked draft")
    expected_pdb = f"/pdb/{family}.pdb.gz"
    if data.get("pdb_file") != expected_pdb:
        raise ValueError(f"{family}: pdb_file must be {expected_pdb!r}, found {data.get('pdb_file')!r}")
    url = data.get("url") or f"/models/{family}/"
    if not isinstance(url, str) or not url.startswith("/models/") or url.startswith("//"):
        raise ValueError(f"{family}: unexpected family URL {url!r}")
    row = {
        "rfam_id": family,
        "url": url,
        "pdb_file": expected_pdb,
    }
    # Keep real metadata including numeric zero and Boolean false; absent
    # values are null, rather than fabricated scores or lengths.
    for key in METADATA_KEYS:
        value = data.get(key)
        row[key] = None if value == "" else value
    return row


def write_index(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    # Back up an existing index outside the website tree, before replacement.
    if path.exists() and path.read_text(encoding="utf-8") != content:
        backup = Path(tempfile.mkdtemp(prefix="rfam-index-backup-")) / path.name
        shutil.copy2(path, backup)
        print(f"Previous index backed up at: {backup}")
    if path.exists() and path.read_text(encoding="utf-8") == content:
        print("Index is already up to date.")
        return
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=path.parent, prefix=".models-",
        suffix=".tmp", delete=False
    ) as handle:
        temp = Path(handle.name)
        handle.write(content)
    try:
        # Keep the generated index readable by Hugo and the deployment user.
        temp.chmod(0o644)
        temp.replace(path)
    finally:
        if temp.exists():
            temp.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="Hugo project directory")
    parser.add_argument("--expect", type=int, help="Require exactly this many shared families")
    parser.add_argument("--apply", action="store_true", help="Write pages and index (otherwise dry run)")
    args = parser.parse_args()
    root = args.root.resolve()
    content_dir = root / "content" / "models"
    index_path = root / "static" / "data" / "models.json"
    if not (root / "hugo.toml").is_file() or not content_dir.is_dir():
        raise ValueError(f"Not the expected Hugo project root: {root}")

    af3 = discover_archives(root / "static" / "pdb")
    nucleo = discover_archives(root / "static" / "pdb_nucleo")
    print(f"AF3 families:               {len(af3):,}")
    print(f"Nucleo families:            {len(nucleo):,}")
    print(f"Shared families:            {len(af3 & nucleo):,}")
    if af3 != nucleo:
        print("AF3 only:", ", ".join(sorted(af3 - nucleo)[:20]) or "none")
        print("Nucleo only:", ", ".join(sorted(nucleo - af3)[:20]) or "none")
        raise ValueError("Family sets differ; no changes made. Check both PDB directories.")
    if args.expect is not None and len(af3) != args.expect:
        raise ValueError(f"Expected {args.expect:,} families but found {len(af3):,}; no changes made.")

    pages = discover_pages(content_dir)
    missing = af3 - pages.keys()
    orphan = pages.keys() - af3
    print(f"Existing family pages:      {len(pages):,}")
    print(f"New pages needed:           {len(missing):,}")
    if orphan:
        print("Pages with no matching data:", ", ".join(sorted(orphan)[:20]))
        raise ValueError("Some existing family pages lack data; no changes made.")

    rows = []
    planned = []
    for family in sorted(af3):
        if family in pages:
            _, data = pages[family]
        else:
            data = new_front_matter(family)
            path = content_dir / f"{family}.md"
            if path.exists():
                raise ValueError(f"Unexpected existing path: {path}")
            text = "---\n" + "".join(
                f"{key}: {json.dumps(value, ensure_ascii=False)}\n" for key, value in data.items()
            ) + "---\n\n"
            planned.append((path, text))
        rows.append(index_row(family, data))

    if len({row["url"] for row in rows}) != len(rows):
        raise ValueError("Duplicate URLs in family index; no changes made.")

    # Validate that data is JSON serializable and contains no NaN/infinity
    # before creating any files.
    serialized = json.dumps(rows, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    n_reference = sum(any(r[k] is not None for k in METADATA_KEYS) for r in rows)
    print(f"Final indexed Rfam families:{len(rows):>9,}")
    print(f"Entries with reference data:{n_reference:>9,}")
    print(f"Index target:               {index_path}")
    if not args.apply:
        print("\nDRY RUN — no files changed. Run again with --apply to write the update.")
        return

    for path, text in planned:
        # Exclusive mode prevents accidentally overwriting a page.
        with path.open("x", encoding="utf-8") as handle:
            handle.write(text)
    write_index(index_path, serialized)
    print(f"\nCreated {len(planned):,} new family pages.")
    print("Existing family pages were preserved.")
    print(f"Index now contains {len(rows):,} unique families.")
    print("Run Hugo again to build and test the updated website.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, yaml.YAMLError) as exc:
        sys.exit(f"ERROR: {exc}")
