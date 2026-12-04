#!/usr/bin/env python3
"""Generate tiny paired-end FASTQ files that assemble cleanly in < 15 seconds."""

import gzip
import os
import random

OUT_FASTQ = os.path.join("test_data", "run", "FASTQ")

SENSE_CODONS = [
    "GCT", "GCC", "GCA", "GCG", "CGT", "CGC", "CGA", "CGG", "AAT", "AAC",
    "GAT", "GAC", "TGT", "TGC", "CAA", "CAG", "GAA", "GAG", "GGT", "GGC",
    "CAT", "CAC", "ATT", "ATC", "CTT", "CTC", "CTG", "AAA", "AAG", "ATG",
    "TTT", "TTC", "CCT", "CCC", "TCT", "TCC", "ACT", "ACC", "TGG", "TAT",
    "TAC", "GTT", "GTC", "GTG",
]


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def build_template_contig(seed: int, n_codons: int = 220) -> str:
    rng = random.Random(seed)
    flank_5p = "".join(rng.choice("ACGT") for _ in range(60))
    orf = "ATG" + "".join(rng.choice(SENSE_CODONS) for _ in range(n_codons - 1)) + "TAA"
    flank_3p = "".join(rng.choice("ACGT") for _ in range(60))
    return flank_5p + orf + flank_3p


def write_paired_reads(sample: str, contig: str, read_len: int = 150, insert_size: int = 320, n_pairs: int = 120):
    os.makedirs(OUT_FASTQ, exist_ok=True)
    r1_path = os.path.join(OUT_FASTQ, f"{sample}_R1.fastq.gz")
    r2_path = os.path.join(OUT_FASTQ, f"{sample}_R2.fastq.gz")
    qual = "I" * read_len

    max_start = len(contig) - insert_size
    with gzip.open(r1_path, "wt") as f1, gzip.open(r2_path, "wt") as f2:
        for i in range(n_pairs):
            start = (i * 7) % max_start
            frag = contig[start : start + insert_size]
            r1_seq = frag[:read_len]
            r2_seq = revcomp(frag[-read_len:])
            f1.write(f"@{sample}:read_{i}/1\n{r1_seq}\n+\n{qual}\n")
            f2.write(f"@{sample}:read_{i}/2\n{r2_seq}\n+\n{qual}\n")


if __name__ == "__main__":
    for idx, sample_name in enumerate(["SAMPLE_A", "SAMPLE_B"], start=1):
        seq = build_template_contig(seed=42 + idx, n_codons=220)
        write_paired_reads(sample_name, seq)
    print(f"Synthetic paired-end FASTQs created in {OUT_FASTQ}")
