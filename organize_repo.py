#!/usr/bin/env python3
"""Organize scattered Waring-Floor / ATG research files and ZIPs into a clean GitHub repository.

Usage:
    python organize_repo.py \\
        --src /path/to/raw_workspace \\
        --dst /path/to/github_repo \\
        [--github-id Essay-cyber] \\
        [--repo-name 3n-2n-open-problem] \\
        [--dry-run]

Features:
- Unpacks all stage ZIP bundles into isolated verify/<stage>/ directories
  (preventing filename collisions among audit.py, bounds.py, offline.py, etc.).
- Deduplicates repeated historical .md/.pdf manuscripts and places exactly one
  clean copy of each under papers/<stage>/ with ASCII filenames.
- Extracts verify/f77_f81/verify_f80_certs.js from the F77–F81 manuscript if present.
- Copies the GitHub scaffold files (README.md, README_zh.md, CITATION.cff, LICENSE,
  .gitignore, run_all_checks.py, .github/workflows/verify.yml, overview/, papers/README.md)
  from the directory where organize_repo.py resides (defaulting to Essay-cyber/3n-2n-open-problem, overridable via flags).
- Prints a completeness checklist showing any missing files (e.g. loose F99–F104 scripts).
"""
from __future__ import annotations

import argparse
import re
import shutil
import zipfile
from pathlib import Path


# Stage zip -> verify subfolder
ZIP_STAGE_MAP: dict[str, str] = {
    "ATG_F14.zip": "f11_f53",
    "ATG_F17.zip": "f11_f53",
    "ATG_F54_F57.zip": "f54_f57",
    "ATG_F58_F62.zip": "f58_f62",
    "ATG_F63_F66.zip": "f63_f66",
    "ATG_F67_F71.zip": "f67_f71",
    "ATG_F72_F76.zip": "f72_f76",
    "ATG_F77_F81.zip": "f77_f81",
    "ATG_F82_F86.zip": "f82_f86",
    "ATG_F87_F92.zip": "f87_f92",
    "ATG_F93_F98.zip": "f93_f98",
    "ATG_F99_F104.zip": "f99_f104",
}

# Canonical manuscript routing (regex on filename -> (papers_subdir, clean_ascii_name))
PAPER_ROUTES: list[tuple[str, str, str | None]] = [
    (r"^ATG_F(11|14|17|20|23|31_F33|34_F37|38_F40|41_F43|44_F45|46_F49|50_F53)\.(md|pdf)$", "F11_F53_foundations", None),
    (r".*F28[–-]F30.*\.(md|pdf)$", "F11_F53_foundations", "ATG_F28_F30"),
    (r"^ATG_F54_F57\.(md|pdf)$", "F54_F57_quadratic_merge", None),
    (r"^ATG_F58_F62\.(md|pdf)$", "F58_F62_tensor_multiplicity", None),
    (r"^ATG_F63_F66\.(md|pdf)$", "F63_F66_rank_and_bsd", None),
    (r"^ATG_F67_F71\.(md|pdf)$", "F67_F71_cf_criterion", None),
    (r"^ATG_F72_F76\.(md|pdf)$", "F72_F76_cf_lower_bound", None),
    (r"^(ATG_F77_F81|.*F77[–-]F81.*)\.(md|pdf)$", "F77_F81_derivatives_naf", "ATG_F77_F81"),
    (r"^ATG_F82_F86\.(md|pdf)$", "F82_F86_selberg_six_pole", None),
    (r"^ATG_F87_F92\.(md|pdf)$", "F87_F92_five_pole_heights", None),
    (r"^ATG_F93_F98\.(md|pdf)$", "F93_F98_four_pole_joint_primes", None),
    (r"^ATG_F99_F104\.(md|pdf)$", "F99_F104_opt_beta_and_sos", None),
]

# Loose verification script routing when not inside a ZIP
LOOSE_VERIFY_MAP: dict[str, str] = {
    "check_f11.py": "f11_f53",
    "check_aft_spectrum.py": "f11_f53",
    "check_atg_four.py": "f11_f53",
    "check_atg_minima.py": "f11_f53",
    "atg_minima.txt": "f11_f53",
    "check_atg_f17.py": "f11_f53",
    "atg_interval.py": "f11_f53",
    "check_atg_f20.py": "f11_f53",
    "check_atg_f23.py": "f11_f53",
    "verify54.py": "f54_f57",
    "bounds54.py": "f54_f57",
    "products54.py": "f54_f57",
    "bounds58.py": "f58_f62",
    "gap59.py": "f58_f62",
    "roots62.py": "f58_f62",
    "audit58.py": "f58_f62",
    # F99–F104 loose files (since ZIP was not generated locally)
    "lift.py": "f99_f104",
    "bounds.py": "f99_f104",
    "smooth.py": "f99_f104",
    "compare.py": "f99_f104",
    "cross.py": "f99_f104",
    "gram.py": "f99_f104",
    "cert.jsonl": "f99_f104",
}

SCAFFOLD_TEXT_FILES = [
    "README.md",
    "README_zh.md",
    "CITATION.cff",
    "LICENSE",
    ".gitignore",
    "run_all_checks.py",
    "organize_repo.py",
    ".github/workflows/verify.yml",
    "overview/RESEARCH_OVERVIEW.md",
    "papers/README.md",
    "verify/f77_f81/verify_f80_certs.js",
]

PLACEHOLDER_TARGETS = {
    "README.md",
    "README_zh.md",
    "CITATION.cff",
    "LICENSE",
    "overview/RESEARCH_OVERVIEW.md",
}


def route_paper(filename: str) -> tuple[str, str] | None:
    for pattern, subdir, fixed_stem in PAPER_ROUTES:
        if re.match(pattern, filename):
            ext = Path(filename).suffix
            clean_name = f"{fixed_stem}{ext}" if fixed_stem else filename
            return subdir, clean_name
    return None


def copy_bytes(dst: Path, data: bytes, dry_run: bool, overwrite: bool = False) -> bool:
    if dst.exists() and not overwrite:
        return False
    if not dry_run:
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes(data)
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description="Build a clean GitHub repository for Waring Floor / ATG (F1–F104).")
    parser.add_argument("--src", type=Path, required=True, help="Source directory containing your raw ZIPs, papers & scripts.")
    parser.add_argument("--dst", type=Path, required=True, help="Destination directory for the organized GitHub repository.")
    parser.add_argument("--github-id", type=str, default="Essay-cyber", help="Your GitHub username / ID (default: Essay-cyber).")
    parser.add_argument("--repo-name", type=str, default="3n-2n-open-problem", help="GitHub repository name (default: 3n-2n-open-problem).")
    parser.add_argument("--f99-dir", type=Path, default=None, help="Optional folder containing loose F99–F104 scripts & cert.jsonl.")
    parser.add_argument("--dry-run", action="store_true", help="Print actions without writing files.")
    args = parser.parse_args()

    src = args.src.resolve()
    dst = args.dst.resolve()
    kit_root = Path(__file__).resolve().parent
    github_id = args.github_id.strip()
    repo_name = (args.repo_name or github_id).strip()

    if not src.exists():
        print(f"ERROR: source directory does not exist: {src}")
        return 1

    print(f"Source      : {src}")
    print(f"Destination : {dst}")
    print(f"GitHub ID   : {github_id}")
    print(f"Repo Name   : {repo_name}")
    print(f"Dry Run     : {args.dry_run}\n")

    papers_placed: set[Path] = set()
    verify_placed = 0

    # 1. Copy scaffold files from kit_root and replace placeholders
    for rel in SCAFFOLD_TEXT_FILES:
        src_file = kit_root / rel
        if not src_file.exists():
            continue
        content = src_file.read_text(encoding="utf-8")
        if rel in PLACEHOLDER_TARGETS:
            content = content.replace("YOUR_GITHUB_ID", github_id).replace("YOUR_REPO_NAME", repo_name)
            if github_id != "Essay-cyber" or repo_name != "3n-2n-open-problem":
                content = content.replace("https://github.com/Essay-cyber/3n-2n-open-problem", f"https://github.com/{github_id}/{repo_name}")
                content = content.replace("Copyright (c) 2026 Essay-cyber", f"Copyright (c) 2026 {github_id}")
                content = content.replace('alias: "Essay-cyber"', f'alias: "{github_id}"')
                content = content.replace("**Author / 维护者**: `Essay-cyber`", f"**Author / 维护者**: `{github_id}`")
                content = content.replace("\n3n-2n-open-problem/\n", f"\n{repo_name}/\n")
                content = content.replace("--github-id Essay-cyber", f"--github-id {github_id}")
                content = content.replace("--repo-name 3n-2n-open-problem", f"--repo-name {repo_name}")
        target = dst / rel
        if not args.dry_run:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(content, encoding="utf-8")
        print(f"[SCAFFOLD] {rel}")

    # 2. Process loose files in --src (papers and loose verification scripts)
    for item in sorted(src.iterdir()):
        if not item.is_file() or item.suffix == ".zip":
            continue
        routed = route_paper(item.name)
        if routed is not None:
            subdir, clean_name = routed
            out = dst / "papers" / subdir / clean_name
            if copy_bytes(out, item.read_bytes(), args.dry_run, overwrite=True):
                papers_placed.add(out)
                print(f"[PAPER]    {item.name} -> papers/{subdir}/{clean_name}")
            # If F77–F81 markdown has embedded JS certificate, also extract it
            if clean_name == "ATG_F77_F81.md":
                txt = item.read_text(encoding="utf-8", errors="ignore")
                m = re.search(r"```javascript\s*(.*?)\s*```", txt, re.S)
                if m:
                    js_out = dst / "verify" / "f77_f81" / "verify_f80_certs.js"
                    copy_bytes(js_out, (m.group(1).strip() + "\n").encode("utf-8"), args.dry_run, overwrite=True)
                    print("           -> extracted verify/f77_f81/verify_f80_certs.js")
        elif item.name in LOOSE_VERIFY_MAP:
            stage = LOOSE_VERIFY_MAP[item.name]
            out = dst / "verify" / stage / item.name
            if copy_bytes(out, item.read_bytes(), args.dry_run, overwrite=True):
                verify_placed += 1
                print(f"[VERIFY]   {item.name} -> verify/{stage}/{item.name}")

    # 3. Process stage ZIP bundles in --src
    for zip_path in sorted(src.glob("*.zip")):
        # Handle duplicate download suffixes like ATG_F67_F71_2.zip gracefully
        canonical_zip = re.sub(r"_\d+\.zip$", ".zip", zip_path.name)
        stage = ZIP_STAGE_MAP.get(canonical_zip)
        if stage is None:
            print(f"[IGNORE]   Unrecognized ZIP: {zip_path.name}")
            continue
        print(f"[UNPACK]   {zip_path.name} -> verify/{stage}/")
        with zipfile.ZipFile(zip_path) as zf:
            for member in zf.infolist():
                if member.is_dir():
                    continue
                fname = Path(member.filename).name
                data = zf.read(member)
                routed = route_paper(fname)
                if routed is not None:
                    subdir, clean_name = routed
                    out = dst / "papers" / subdir / clean_name
                    # Do not overwrite a newer/direct copy already placed
                    if out not in papers_placed:
                        if copy_bytes(out, data, args.dry_run, overwrite=False):
                            papers_placed.add(out)
                            print(f"  [PAPER]  {fname} -> papers/{subdir}/{clean_name}")
                    continue
                # Verification scripts, logs, JSON/JSONL certificates go into verify/<stage>/
                out = dst / "verify" / stage / fname
                if copy_bytes(out, data, args.dry_run, overwrite=True):
                    verify_placed += 1

    # 4. Optional explicit --f99-dir for loose F99–F104 scripts (audit.py, lift.py, cert.jsonl, etc.)
    if args.f99_dir is not None:
        f99_src = args.f99_dir.resolve()
        if f99_src.exists():
            print(f"[F99–F104] Importing from {f99_src}")
            for item in sorted(f99_src.iterdir()):
                if not item.is_file():
                    continue
                routed = route_paper(item.name)
                if routed is not None:
                    subdir, clean_name = routed
                    out = dst / "papers" / subdir / clean_name
                    copy_bytes(out, item.read_bytes(), args.dry_run, overwrite=True)
                    papers_placed.add(out)
                elif item.suffix in {".py", ".log", ".jsonl", ".json", ".js", ".cjs"}:
                    out = dst / "verify" / "f99_f104" / item.name
                    copy_bytes(out, item.read_bytes(), args.dry_run, overwrite=True)
                    verify_placed += 1

    # 5. Completeness audit
    print("\n" + "=" * 72)
    print(f"DONE: placed {len(papers_placed)} unique manuscripts, {verify_placed} verification files.")
    expected_stages = [
        ("f54_f57", "verify54.py"),
        ("f58_f62", "bounds58.py"),
        ("f63_f66", "bounds63.py"),
        ("f67_f71", "offline.py"),
        ("f72_f76", "offline.py"),
        ("f77_f81", "verify_f80_certs.js"),
        ("f82_f86", "offline.py"),
        ("f87_f92", "verify.py"),
        ("f93_f98", "check4.py"),
        ("f99_f104", "audit.py"),
    ]
    missing = []
    for st, entry in expected_stages:
        check_path = dst / "verify" / st / entry
        if not args.dry_run and not check_path.exists():
            missing.append(f"verify/{st}/{entry}")
    if missing:
        print("\nREMINDER — the following verification directories were not found in --src:")
        for m in missing:
            print(f"  - {m}")
        print("Copy those files into the indicated folders (or pass --f99-dir) before pushing.")
    else:
        print("\nAll primary verification entry points are in place!")
    print("=" * 72)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
