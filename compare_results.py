import argparse
import gzip
import hashlib
from pathlib import Path


def digest(path):
                                    
    hasher = hashlib.sha256()
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            hasher.update(block)
    return hasher.hexdigest()


def collect(root):
    return {path.relative_to(root): path for path in root.rglob("*") if path.is_file()}


def main():
    parser = argparse.ArgumentParser(description="Compare original and refined pipeline results")
    parser.add_argument("original", type=Path)
    parser.add_argument("refined", type=Path)
    args = parser.parse_args()

    original = collect(args.original)
    refined = collect(args.refined)
    all_paths = sorted(set(original) | set(refined))
    changed = 0
    for relative in all_paths:
        if relative not in original:
            print(f"ONLY_REFINED\t{relative}")
            changed += 1
        elif relative not in refined:
            print(f"ONLY_ORIGINAL\t{relative}")
            changed += 1
        elif digest(original[relative]) != digest(refined[relative]):
            print(f"CHANGED\t{relative}")
            changed += 1
    print(f"compared={len(all_paths)} changed={changed}")
    raise SystemExit(1 if changed else 0)


if __name__ == "__main__":
    main()
