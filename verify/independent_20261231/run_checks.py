"""Reproduce the research checks of 29–31 December 2026 from any directory."""
import argparse
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHECKS = (
    "Waring_Full_Quotient_Check.py",
    "Waring_Mixed_Scaling_Check.py",
    "Waring_Quotient_Alternative_Check.py",
    "Waring_Reference_Decoding_Check.py",
    "Waring_Anchor_Root_Check.py",
    "Waring_Quadratic_Lifting_Check.py",
    "Waring_Reference_Reconstruction_Check.py",
    "Waring_Cubic_Lifting_Check.py",
    "Waring_Tangent_Directions_Check.py",
    "Waring_Adjacent_Resultants_Check.py",
    "Waring_23_Rows_Check.py",
    "Waring_Two_Ends_Check.py",
    "Waring_Weighted_Gaps_Check.py",
    "Waring_Quadratic_Transfer_Check.py",
    "Waring_Repeated_Root_Check.py",
    "Waring_Local_Branches_Check.py",
    "Waring_Forced_Singularity_Check.cjs",
    "Waring_Signed_Conic_Check.py",
    "Waring_Quadratic_Relations_Check.py",
    "Waring_Dyadic_Product_Check.py",
    "Waring_Dyadic_Control_Check.py",
    "Waring_Dyadic_Orbit_Check.py",
    "Waring_Dyadic_Tradeoff_Check.py",
    "Waring_Signed_Interpolation_Check.py",
    "Waring_Two_Scale_Contact_Check.py",
    "Waring_Quartic_Window_Check.py",
    "Waring_Common_Divisors_Check.py",
    "Waring_Three_Shifts_Check.cjs",
    "Waring_Cubic_Height_Check.py",
    "Waring_Three_Place_Cubic_Check.py",
    "Waring_Signed_Error_Check.py",
    "Waring_Determinant_Check.py",
    "Waring_Cyclotomic_Interpolation_Check.py",
    "Waring_Fixed_Quotient_Check.py",
    "Waring_Mixed_Residue_Blocks_Check.py",
    "Waring_Block_Profile_Check.py",
    "Waring_Linear_Index_Blocks_Check.py",
    "Waring_Linear_Window_Check.py",
    "Waring_Reciprocal_Window_Check.py",
    "Waring_Algebraic_Directions_Check.py",
    "Waring_Off_Center_Check.py",
)
SYMBOLIC = {
    "Waring_Quadratic_Lifting_Check.py",
    "Waring_Reference_Reconstruction_Check.py",
    "Waring_Reference_Decoding_Check.py",
}
CORE = CHECKS[:2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=["all", "core", "stdlib", "symbolic", "node"],
                        default="all", help="Select checks. The optional GMP example is separate.")
    args = parser.parse_args()
    node = shutil.which("node")
    count = 0
    for name in CHECKS:
        is_node = name.endswith(".cjs")
        group = "node" if is_node else "symbolic" if name in SYMBOLIC else "stdlib"
        if args.group not in ("all", group) and not (args.group == "core" and name in CORE):
            continue
        if is_node and node is None:
            sys.exit("Node.js is required for the two JavaScript appendices. See README.md.")
        command = [node] if is_node else [sys.executable, "-I", "-B", "-X", "utf8"]
        print(f"\n>>> {name}", flush=True)
        subprocess.run([*command, str(HERE / name)], cwd=HERE, check=True)
        count += 1
    print(f"\nPassed {count} checks ({args.group}). The conjecture remains open.")


if __name__ == "__main__":
    main()
