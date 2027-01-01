"""Run the offline analyses from any working directory."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
ITEMS = {p.parent.name: p for subdir in ("figures", "tables", "analyses")
         for p in sorted((ROOT / subdir).glob("*/run.py"))}


def verify():
    expected = {p.relative_to(ROOT).as_posix()
                for group in ("analyses", "figures", "tables")
                for pattern in ("*/input/**/*", "*/preview.png", "*/reference.tsv")
                for p in (ROOT / group).glob(pattern) if p.is_file() and not p.name.startswith(".")}
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, relative = line.split("  ", 1)
        if relative not in expected:
            raise SystemExit(f"Missing, repeated or unexpected file: {relative}")
        expected.remove(relative)
        if hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"File checksum mismatch: {relative}")
    if expected:
        raise SystemExit(f"Unlisted input or reference: {sorted(expected)[0]}")
    print("All reference files and analysis inputs match.", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run without -O. Reproduction checks require Python assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("items", nargs="*", help="Item names, as printed by --list")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--list", action="store_true", help="List analyses")
    group.add_argument("--all", action="store_true", help="Run every analysis")
    group.add_argument("--verify", action="store_true", help="Verify input and reference checksums")
    args = parser.parse_args()
    if args.items and (args.list or args.all or args.verify):
        parser.error("Use either named items or one option.")
    if args.verify:
        return verify()
    if args.list or not (args.all or args.items):
        for name, script in ITEMS.items():
            title = script.with_name("README.md").read_text(encoding="utf8").splitlines()[0]
            print(f"{name:14} {title.lstrip('# ')}")
        return
    for name in args.items:
        if name not in ITEMS:
            parser.error(f"Unknown item {name}. Use --list for names.")
    if args.all:
        verify()
    for name in ITEMS if args.all else args.items:
        print(f"\n[{name}]", flush=True)
        script = ITEMS[name]
        subprocess.run([sys.executable, "-B", str(script)], cwd=script.parent, check=True)
        out = script.parent / "output"
        if name.startswith("table-"):
            if (out / "table.tsv").read_bytes() != script.with_name("reference.tsv").read_bytes():
                raise SystemExit(f"{name} differs from the reference table")
        elif name.startswith("figure-"):
            (png,) = out.glob("*.png")
            if png.read_bytes() != script.with_name("preview.png").read_bytes():
                print("PNG differs from the reference. Check fonts and rendering versions.")
    print("\nCompleted requested analyses.")


if __name__ == "__main__":
    main()
