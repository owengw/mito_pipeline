#!/usr/bin/env python3
"""m10_check_ess.py — Check ESS convergence from BEAST2 log files."""
import sys
import os
import csv
import math

bsp_dir = sys.argv[1]

def compute_ess(values):
    """Compute ESS using autocorrelation method."""
    n = len(values)
    if n < 10:
        return 0
    mean = sum(values) / n
    var  = sum((x - mean)**2 for x in values) / n
    if var == 0:
        return 0
    # Autocorrelation up to lag 100 or n//2
    max_lag = min(100, n // 2)
    rho_sum = 0.0
    for lag in range(1, max_lag + 1):
        rho = sum((values[i] - mean) * (values[i + lag] - mean)
                  for i in range(n - lag)) / ((n - lag) * var)
        if rho < 0.05:
            break
        rho_sum += rho
    ess = n / (1 + 2 * rho_sum)
    return ess

ess_results = []
for fname in sorted(os.listdir(bsp_dir)):
    if not (fname.startswith("BSP_") and fname.endswith(".log")):
        continue
    run_dir  = fname[:-4]          # strip .log
    log_file = os.path.join(bsp_dir, fname)
    # Read log, skip comments
    headers = None
    rows    = []
    with open(log_file) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if headers is None:
                headers = parts
            else:
                try:
                    rows.append([float(x) for x in parts])
                except ValueError:
                    pass
    if not headers or not rows:
        continue
    # Discard first 10% as burnin
    burnin = len(rows) // 10
    rows   = rows[burnin:]
    # Compute ESS for posterior (column index 1 typically)
    post_idx = headers.index('posterior') if 'posterior' in headers else 1
    post_vals = [r[post_idx] for r in rows]
    ess = compute_ess(post_vals)
    status = "OK" if ess >= 200 else "LOW — consider longer chain"
    ess_results.append({'run': run_dir, 'ESS_posterior': f"{ess:.0f}", 'status': status})
    print(f"  {run_dir}: ESS(posterior) = {ess:.0f} [{status}]")

# Write ESS summary
out_tsv = os.path.join(bsp_dir, 'ess_summary.tsv')
with open(out_tsv, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['run', 'ESS_posterior', 'status'], delimiter='\t')
    w.writeheader()
    w.writerows(ess_results)
print(f"ESS summary written: {out_tsv}")
