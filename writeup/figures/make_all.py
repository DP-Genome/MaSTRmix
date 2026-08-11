"""Build every report figure.

    python make_all.py                     # defaults, reads the repository
    python make_all.py --calls X --runs Y  # point the whole set at another run

Figure 4 walks every mixture BAM the first time and caches the result to out/delivered_ratios.tsv,
so a rebuild is fast; delete that file to force a re-measure.
"""

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

FIGURES = [
    ("fig1_mechanism.py", "mechanism schematic"),
    ("fig2_pipeline.py", "pipeline architecture"),
    ("fig3_peel.py", "one locus before and after the peel"),
    ("fig4_ratios.py", "delivered against nominal mixture ratio"),
    ("fig5_pairings.py", "the 3:1 gain per sample pairing"),
    ("fig6_outcomes.py", "call outcomes, four ways"),
    ("fig7_phi.py", "ratio estimator against truth"),
]


def main():
    passthrough = sys.argv[1:]
    failed = []
    for script, what in FIGURES:
        print(f"\n== {script}  ({what})")
        done = subprocess.run([sys.executable, str(HERE / script), *passthrough],
                              cwd=HERE, capture_output=True, text=True)
        print(done.stdout.rstrip() or "  (no output)")
        if done.returncode != 0:
            failed.append(script)
            print(done.stderr.rstrip()[-1200:])
    print()
    if failed:
        print(f"FAILED: {', '.join(failed)}")
        return 1
    print(f"all {len(FIGURES)} figures built")
    return 0


if __name__ == "__main__":
    sys.exit(main())
