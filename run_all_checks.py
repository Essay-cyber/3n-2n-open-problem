#!/usr/bin/env python3
"""Master offline verification runner for Waring Floor / ATG (F1–F104).

Zero third-party dependencies (Python 3.10+ stdlib only).
Read-only by default: never runs scripts that overwrite certificate files
(such as products54.py or gram.py) unless --regenerate is explicitly passed.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class CheckSpec:
    stage: str
    workdir: str
    cmd: tuple[str, ...]
    mode: str = "fast"  # "fast" | "slow" | "regenerate"
    runtime: str = "python"  # "python" | "node"
    note: str = ""


CHECKS: tuple[CheckSpec, ...] = (
    # F11–F53 early scripts (optional; executed only if present)
    CheckSpec("f11_f53", "verify/f11_f53", ("check_f11.py",), "slow", "python", "Early F11 check"),
    CheckSpec("f11_f53", "verify/f11_f53", ("check_atg_f20.py",), "slow", "python", "Early F20 check"),
    CheckSpec("f11_f53", "verify/f11_f53", ("check_atg_f23.py",), "slow", "python", "Early F23 check"),

    # F54–F57
    CheckSpec("f54_f57", "verify/f54_f57", ("verify54.py",), "fast", "python", "9 irreducible quadratic JSON certificates"),
    CheckSpec("f54_f57", "verify/f54_f57", ("bounds54.py",), "fast", "python", "Uniform quadratic volume bounds"),
    CheckSpec("f54_f57", "verify/f54_f57", ("products54.py",), "regenerate", "python", "Re-search & overwrite JSON certificates"),

    # F58–F62
    CheckSpec("f58_f62", "verify/f58_f62", ("bounds58.py",), "fast", "python", "Multivariable tensor rank bounds (k <= 256)"),
    CheckSpec("f58_f62", "verify/f58_f62", ("gap59.py",), "fast", "python", "n=39, 63 common-root gap examples"),
    CheckSpec("f58_f62", "verify/f58_f62", ("roots62.py",), "fast", "python", "76/37-fold vanishing order checks"),
    CheckSpec("f58_f62", "verify/f58_f62", ("audit58.py",), "slow", "python", "Independent prime-power & contraction audits"),

    # F63–F66
    CheckSpec("f63_f66", "verify/f63_f66", ("bounds63.py",), "fast", "python", "154/170 rank bounds, covolumes & Frey slopes"),
    CheckSpec("f63_f66", "verify/f63_f66", ("audit63.py",), "fast", "python", "216 nested chains & 4,054 integral models"),
    CheckSpec("f63_f66", "verify/f63_f66", ("span65.py",), "slow", "python", "405 binary form families (264,825 rows)"),

    # F67–F71
    CheckSpec("f67_f71", "verify/f67_f71", ("-I", "-S", "-B", "offline.py", "uniform67.py"), "fast", "python", "256-layer area & CF jump certificates"),
    CheckSpec("f67_f71", "verify/f67_f71", ("-I", "-S", "-B", "offline.py", "audit67.py"), "slow", "python", "4.14M prime-power & CF branch audits"),

    # F72–F76
    CheckSpec("f72_f76", "verify/f72_f76", ("-I", "-S", "-B", "offline.py", "estimate72.py"), "fast", "python", "q > P^0.501 & divisor tail < 10^-465000"),
    CheckSpec("f72_f76", "verify/f72_f76", ("-I", "-S", "-B", "offline.py", "rank75.py"), "fast", "python", "169/191 rank bounds & layer-151 switch"),
    CheckSpec("f72_f76", "verify/f72_f76", ("-I", "-S", "-B", "offline.py", "audit72.py"), "fast", "python", "72 parameter sets, determinants & CF audits"),

    # F77–F81
    CheckSpec("f77_f81", "verify/f77_f81", ("verify_f80_certs.js",), "fast", "node", "n=39, 63 ordinary-derivative 3rd quadratics"),

    # F82–F86
    CheckSpec("f82_f86", "verify/f82_f86", ("-I", "-S", "-B", "offline.py"), "fast", "python", "F82 hull, F85 pole classification & F86 6-pole checks"),
    CheckSpec("f82_f86", "verify/f82_f86", ("selberg84.cjs",), "slow", "node", "367-rectangle Selberg exclusion (z=0.581/0.5805)"),

    # F87–F92
    CheckSpec("f87_f92", "verify/f87_f92", ("verify.py",), "fast", "python", "225-term Bernstein positivity & 5-pole identities"),
    CheckSpec("f87_f92", "verify/f87_f92", ("rates.py",), "fast", "python", "5-pole & 6-pole asymptotic height budgets"),
    CheckSpec("f87_f92", "verify/f87_f92", ("rays.py",), "fast", "python", "7-adic & 11-adic infinite denominator rays"),
    CheckSpec("f87_f92", "verify/f87_f92", ("height.py",), "slow", "python", "Exact heights up to n=669"),

    # F93–F98
    CheckSpec("f93_f98", "verify/f93_f98", ("check4.py",), "fast", "python", "4-pole identities & 72 integral cross-checks"),
    CheckSpec("f93_f98", "verify/f93_f98", ("audit.py",), "fast", "python", "Simultaneous 7/11/13 valuations at n > 2.75e10"),
    CheckSpec("f93_f98", "verify/f93_f98", ("joint.py",), "fast", "python", "4-pole 3-adic infinite ray & 17-adic at n=1.845e11"),
    CheckSpec("f93_f98", "verify/f93_f98", ("budget.py",), "fast", "python", "Full-band budgets & h0 lower bounds"),
    CheckSpec("f93_f98", "verify/f93_f98", ("four.py",), "slow", "python", "4-pole exact primitive triples up to n=669"),

    # F99–F104
    CheckSpec("f99_f104", "verify/f99_f104", ("audit.py",), "fast", "python", "24 sum-of-squares lattice exclusion certificates"),
    CheckSpec("f99_f104", "verify/f99_f104", ("lift.py",), "fast", "python", "3 infinite 17-adic denominator rays"),
    CheckSpec("f99_f104", "verify/f99_f104", ("bounds.py",), "fast", "python", "Optimal beta_* ~ 0.381776 & carry bounds"),
    CheckSpec("f99_f104", "verify/f99_f104", ("cross.py",), "fast", "python", "Independent 3-pole residue & division check"),
    CheckSpec("f99_f104", "verify/f99_f104", ("smooth.py",), "slow", "python", "Exhaustive 4-pole search up to 10^9 / 10^6"),
    CheckSpec("f99_f104", "verify/f99_f104", ("compare.py",), "slow", "python", "15 exact rational/4-pole height comparisons"),
    CheckSpec("f99_f104", "verify/f99_f104", ("gram.py",), "regenerate", "python", "Regenerate cert.jsonl lattice bases"),
)


def script_target(spec: CheckSpec) -> str:
    for tok in spec.cmd:
        if not tok.startswith("-"):
            return tok
    return spec.cmd[-1]


def build_argv(spec: CheckSpec) -> list[str]:
    if spec.runtime == "node":
        return ["node", *spec.cmd]
    # Keep isolated -I only when offline.py handles sys.path itself;
    # otherwise use -S -B so local directory imports work cleanly.
    if spec.cmd and spec.cmd[0] == "-I":
        return [sys.executable, *spec.cmd]
    return [sys.executable, "-S", "-B", *spec.cmd]


def main() -> int:
    parser = argparse.ArgumentParser(description="Run exact offline verification checks (F1–F104).")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--fast", action="store_true", help="Run fast checks only (default).")
    group.add_argument("--all", action="store_true", help="Run both fast and slow checks.")
    parser.add_argument("--stage", type=str, default=None, help="Run only a specific stage (e.g. f72_f76).")
    parser.add_argument("--regenerate", action="store_true", help="Also run certificate-regenerating scripts.")
    parser.add_argument("--list", action="store_true", help="List all configured checks and exit.")
    parser.add_argument("--strict-missing", action="store_true", help="Fail if any configured script is missing.")
    parser.add_argument("--verbose", action="store_true", help="Print full stdout of every check.")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent

    if args.list:
        print(f"{'STAGE':<10} {'MODE':<10} {'RUNTIME':<7} {'WORKDIR / COMMAND':<48} NOTE")
        print("-" * 110)
        for c in CHECKS:
            target = repo_root / c.workdir / script_target(c)
            mark = "" if target.exists() else " [missing]"
            print(f"{c.stage:<10} {c.mode:<10} {c.runtime:<7} {c.workdir + '/' + ' '.join(c.cmd):<48} {c.note}{mark}")
        return 0

    run_all = args.all
    has_node = shutil.which("node") is not None

    selected: list[CheckSpec] = []
    for c in CHECKS:
        if args.stage and c.stage != args.stage:
            continue
        if c.mode == "regenerate" and not args.regenerate:
            continue
        if c.mode == "slow" and not run_all and not args.stage:
            continue
        selected.append(c)

    if not selected:
        print(f"No checks matched stage={args.stage!r}. Use --list to inspect stages.")
        return 2

    passed = failed = skipped = 0
    results: list[tuple[str, str, str, float]] = []

    for c in selected:
        cwd = repo_root / c.workdir
        entry = cwd / script_target(c)
        label = f"{c.stage}: {' '.join(c.cmd)}"

        if not entry.exists():
            if args.strict_missing:
                print(f"[FAIL] {label} (missing: {entry})")
                failed += 1
                results.append(("FAIL", label, "missing file", 0.0))
            else:
                print(f"[SKIP] {label} (not found locally)")
                skipped += 1
                results.append(("SKIP", label, "not found", 0.0))
            continue

        if c.runtime == "node" and not has_node:
            print(f"[SKIP] {label} (node not installed)")
            skipped += 1
            results.append(("SKIP", label, "no node", 0.0))
            continue

        t0 = time.monotonic()
        argv = build_argv(c)
        proc = subprocess.run(argv, cwd=cwd, capture_output=True, text=True)
        dt = time.monotonic() - t0

        if proc.returncode == 0:
            passed += 1
            print(f"[PASS] {label} ({dt:.2f}s)")
            if args.verbose and proc.stdout.strip():
                print(proc.stdout.rstrip())
            results.append(("PASS", label, "", dt))
        else:
            failed += 1
            print(f"[FAIL] {label} ({dt:.2f}s, exit={proc.returncode})")
            if proc.stdout.strip():
                print("  --- stdout ---")
                print(proc.stdout.rstrip())
            if proc.stderr.strip():
                print("  --- stderr ---")
                print(proc.stderr.rstrip())
            results.append(("FAIL", label, f"exit {proc.returncode}", dt))

    print("\n" + "=" * 72)
    print(f"SUMMARY: {passed} passed, {failed} failed, {skipped} skipped (total {len(selected)})")
    print("=" * 72)
    return 1 if failed > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
