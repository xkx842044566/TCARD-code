# phase5_multiseed.py
from pathlib import Path
import json, csv
import numpy as np
import phase5_validation as p5

SEEDS = [41, 136, 270, 313, 576, 1000, 1728, 2717, 3140, 8886]
OUT_DIR = Path("validation_multiseed_output")
OUT_DIR.mkdir(exist_ok=True)

all_rows = []  # (seed, design, pos_acc, neg_acc, gap, ...)

for seed in SEEDS:
    # Set the seed used inside phase5 for problem sampling
    p5.VAL_SEED = seed
    p5.OUT_DIR = OUT_DIR / f"seed_{seed}"
    p5.OUT_DIR.mkdir(exist_ok=True)
    p5.main()  # runs the full validation for this seed
    
    # Load the summary this seed produced
    with open(p5.OUT_DIR / "validation_summary.csv") as f:
        for row in csv.DictReader(f):
            row["seed"] = seed
            all_rows.append(row)

# Aggregate across seeds per design
from collections import defaultdict
by_design = defaultdict(list)
for row in all_rows:
    by_design[row["design"]].append(float(row["gap_pos_minus_neg"]))

agg = []
for design, gaps in by_design.items():
    arr = np.array(gaps)
    agg.append({
        "design": design,
        "n_seeds": len(arr),
        "gap_mean": arr.mean(),
        "gap_sd": arr.std(ddof=1),
        "gap_se": arr.std(ddof=1) / np.sqrt(len(arr)),
        "gap_min": arr.min(),
        "gap_max": arr.max(),
    })

with open(OUT_DIR / "validation_multiseed_summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(agg[0].keys()))
    w.writeheader()
    w.writerows(agg)