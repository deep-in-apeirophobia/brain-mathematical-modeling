"""Rerun everything from the regional maps to the report. About twenty minutes on four cores.

  python run_all.py            tests, held-out prediction test, ADHD stage, report data, report page
  python run_all.py --quick    smaller searches, to check that the pipeline runs (writes only to results/quick/ and ignored private data)

The regional maps themselves (data/private/cnp_betas.npz) are rebuilt by the scripts in data/pipeline/.
"""
import subprocess
import sys

quick = ["--quick"] if "--quick" in sys.argv else []
for step in (["tests/test_all.py"], ["predict.py"] + quick, ["adhd.py"] + quick, ["export_report_data.py"] + quick, ["build_report.py"] + quick):
    print("==>", " ".join(step), flush=True)
    subprocess.run([sys.executable] + step, check=True)
