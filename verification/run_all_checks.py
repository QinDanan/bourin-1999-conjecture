#!/usr/bin/env python3
"""Run all independent verification scripts for the Bourin (1999) conjecture paper."""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "verify_bourin_disproof_and_lowdim.py",
    "verify_bourin_sharp_constant.py",
]

def main():
    for name in SCRIPTS:
        path = os.path.join(HERE, name)
        print(f"\n>>> Running {name} ...")
        res = subprocess.run([sys.executable, path], check=False)
        if res.returncode != 0:
            sys.exit(res.returncode)
    print("\nALL VERIFICATION SUITES PASSED.")

if __name__ == "__main__":
    main()
