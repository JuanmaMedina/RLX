#!/usr/bin/env python3
"""Lightweight mock of run_mobscan.py for testing the Snakemake DAG."""

import os
import sys

in_faa = sys.argv[1]
out_dir = sys.argv[2]
mobscan_sub = os.path.join(out_dir, "mobscan")
os.makedirs(mobscan_sub, exist_ok=True)

sample_prefix = os.path.basename(out_dir)
out_tsv = os.path.join(mobscan_sub, f"{sample_prefix}_mobscan.tsv")

with open(in_faa) as fin, open(out_tsv, "w") as fout:
    for line in fin:
        if line.startswith(">"):
            header = line[1:].strip().split()[0]
            fout.write(f"{header}\tT4SS_profile_MOBF\t1e-25\n")
