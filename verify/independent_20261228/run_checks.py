"""Run the 27–28 December research checks from any working directory."""
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PYTHON_CHECKS = (
    "Waring_Common_Parameter_Check.py",
    "Waring_Depth_Transfer_Check.py",
    "Waring_Jacobi_Translation_Check.py",
    "Waring_Joint_Power_Bits_Check.py",
    "Waring_Pair_Descent_Check.py",
    "Waring_Power_Relations_Check.py",
    "Waring_Quadratic_Fibers_Check.py",
    "Waring_SAC_Block_Quotients_Check.py",
    "Waring_SAC_Fixed_Depth_Check.py",
    "Waring_SAC_Global_Degree_Check.py",
    "Waring_SAC_Marked_Check.py",
    "Waring_SAC_Neighbor_Rigidity_Check.py",
    "Waring_SAC_Phase_Separation_Check.py",
    "Waring_SAC_Split_Phase_Check.py",
    "Waring_SAC_Twists_Check.py",
    "Waring_Short_Congruence_Check.py",
    "Waring_Ternary_Inverse_Check.py",
    "Waring_Window_Cost_Check.py",
)
NODE_CHECK = "Waring_SAC_Square_Bits_Check.cjs"


def main():
    node = shutil.which("node")
    if node is None:
        sys.exit("Node.js is required for the square-record appendices. See README.md.")
    jobs = [(name, [sys.executable, "-I", "-B", "-X", "utf8"]) for name in PYTHON_CHECKS]
    jobs.append((NODE_CHECK, [node]))
    for name, command in jobs:
        print(f"\n>>> {name}", flush=True)
        subprocess.run([*command, str(HERE / name)], cwd=HERE, check=True)
    print(f"\nPassed {len(PYTHON_CHECKS)} Python checks and both JavaScript appendices.")
    print("These checks cover calculations and examples. The conjecture remains open.")


if __name__ == "__main__":
    main()
