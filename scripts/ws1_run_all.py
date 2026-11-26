#!/usr/bin/env python3
"""
Resumable sequential pipeline runner for Workstream 1 (Steps 1 through 5).
Runs strictly sequentially with IQ-TREE 3 -T 4 max budget.
Each step skips already-completed IQ-TREE runs automatically.
"""

import subprocess
import sys
import time

STEPS = [
    ("Step 1: Re-infer 9 deposited trees + PMSF LG+C20+F+G", ["python3", "-u", "scripts/ws1_01_reinfer_deposited_trees.py"]),
    ("Step 2: De novo alignment sensitivity (MAFFT-L-INS-i & FAMSA + trimAl)", ["python3", "-u", "scripts/ws1_02_denovo_alignment_sensitivity.py"]),
    ("Step 3: Formal IQ-TREE 3 AU/SH/KH topology tests", ["python3", "-u", "scripts/ws1_03_topology_tests.py"]),
    ("Step 4: Rigorous 89-taxon PDE-vs-RdRp congruence & RF decomposition", ["python3", "-u", "scripts/ws1_04_pde_rdrp_congruence.py"]),
    ("Step 5: Generate publication-grade empirical figures", ["python3", "-u", "scripts/ws1_05_make_figures.py"]),
]

if __name__ == "__main__":
    t_all = time.time()
    for label, cmd in STEPS:
        print(f"\n============================================================", flush=True)
        print(f"STARTING {label}", flush=True)
        print(f"============================================================", flush=True)
        t0 = time.time()
        rc = subprocess.call(cmd)
        dt = time.time() - t0
        if rc != 0:
            print(f"[ERROR] {label} failed with exit code {rc} after {dt:.1f}s", flush=True)
            sys.exit(rc)
        print(f"[OK] Finished {label} in {dt/60:.2f} min", flush=True)
    print(f"\n[ALL DONE] Workstream 1 pipeline completed in {(time.time()-t_all)/60:.2f} min!", flush=True)
