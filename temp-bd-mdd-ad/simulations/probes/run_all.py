"""Run the four probes in order. From simulations/:
OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 nix-shell --run "python probes/run_all.py"
"""

import time

import p1_stress_unipolar
import p2_bd_stress
import p3_timescales
import p4_mdd_stress_subset

if __name__ == "__main__":
    for mod in (p1_stress_unipolar, p2_bd_stress, p3_timescales, p4_mdd_stress_subset):
        t0 = time.time()
        print(f"== {mod.__name__}", flush=True)
        mod.main()
        print(f"== {mod.__name__}: {time.time() - t0:.0f} s", flush=True)
