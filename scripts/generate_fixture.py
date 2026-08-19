#!/usr/bin/env python3
"""
Generate a small synthetic reference + paired-end reads + truth VCF for
CI and local testing.

Deliberately includes a mix of easy and hard cases so the benchmark
actually differentiates caller behavior instead of every caller scoring
a trivial 1.0/1.0/1.0 — see README "Debugging notes" for why this matters:

  - isolated, easy clonal SNVs (every caller should get these)
  - a cluster of nearby SNVs (representation/normalization stress test)
  - a SNV inside a homopolymer run (alignment/indel-adjacent stress test)
  - low-frequency ("subclonal") SNVs present in only a fraction of reads
    (stresses germline callers that assume diploid ~50% VAF, vs.
    LoFreq/Mutect2 which are built to catch low-VAF variants)

Usage:
    python scripts/generate_fixture.py --outdir tests/fixtures --seed 7
"""
import argparse
import random
from pathlib import Path

BASES = "ACGT"


def random_seq(n, rng):
    return "".join(rng.choice(BASES) for _ in range(n))


def revcomp(seq):
    comp = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    return "".join(comp[b] for b in reversed(seq))


def build_reference(rng, length=4000):
    seq = list(random_seq(length, rng))
    # Insert a couple of homopolymer runs to stress-test indel-adjacent
    # SNV calling in more than one spot.
    for start in (900, 2500):
        for i in range(start, start + 12):
            seq[i] = "A"
    return "".join(seq)


def pick_alt(ref_base, rng):
    return rng.choice([b for b in BASES if b != ref_base])


def introduce_variants(ref, rng):
    """
    Return (mutated_seq, clonal_variants, subclonal_variants).

    clonal_variants / subclonal_variants: list of (0-based pos, ref, alt, vaf)
    mutated_seq has ALL variants applied (used as the "full" haplotype from
    which subclonal reads are sampled at their target VAF).
    """
    mutated = list(ref)
    clonal = []
    subclonal = []

    def mutate_at(pos):
        ref_base = mutated[pos]
        alt_base = pick_alt(ref_base, rng)
        mutated[pos] = alt_base
        return ref_base, alt_base

    reserved = set()
    for cluster_start in (1200, 3000):
        reserved.update({cluster_start, cluster_start + 3, cluster_start + 7})
    reserved.update({911, 2511})
    reserved.update({600, 1800, 2200, 3300, 3600})

    # 15 isolated, easy clonal SNVs spread across the genome, avoiding
    # the positions reserved for clusters/homopolymers/subclonal cases.
    candidate_positions = [p for p in range(50, 3800) if p not in reserved]
    easy_positions = rng.sample(candidate_positions, 15)
    for pos in easy_positions:
        ref_base, alt_base = mutate_at(pos)
        clonal.append((pos, ref_base, alt_base, 1.0))

    # Two clusters of nearby SNVs (representation/normalization stress test).
    for cluster_start in (1200, 3000):
        for offset in (0, 3, 7):
            pos = cluster_start + offset
            ref_base, alt_base = mutate_at(pos)
            clonal.append((pos, ref_base, alt_base, 1.0))

    # SNVs right at the edge of each homopolymer run (hard case).
    for pos in (911, 2511):
        ref_base, alt_base = mutate_at(pos)
        clonal.append((pos, ref_base, alt_base, 1.0))

    # Low-frequency ("subclonal") SNVs at a few VAFs — the real
    # differentiator between callers built for low-VAF sensitivity
    # (LoFreq, Mutect2) and germline callers tuned around ~50%/100% VAF.
    subclonal_specs = [
        (600, 0.30),
        (1800, 0.20),
        (2200, 0.10),
        (3300, 0.15),
        (3600, 0.25),
    ]
    for pos, vaf in subclonal_specs:
        ref_base, alt_base = mutate_at(pos)
        subclonal.append((pos, ref_base, alt_base, vaf))

    clonal.sort(key=lambda v: v[0])
    subclonal.sort(key=lambda v: v[0])
    return "".join(mutated), clonal, subclonal


def simulate_reads(seq, ref, subclonal, rng, read_len=100, coverage=15, frag_len=300):
    """
    Simulate paired-end reads from `seq` (the fully-mutated haplotype).
    For each subclonal variant, each read covering that position is
    reverted back to the reference base with probability (1 - vaf), so
    the variant appears at approximately its target VAF across all reads.
    """
    n_reads_pairs = (len(seq) * coverage) // (2 * read_len)
    reads_r1, reads_r2 = [], []

    for i in range(n_reads_pairs):
        start = rng.randint(0, max(0, len(seq) - frag_len))
        end = start + frag_len
        frag = list(seq[start:end])
        if len(frag) < read_len:
            continue

        # Revert subclonal positions in this fragment with prob (1 - vaf).
        for pos, ref_base, alt_base, vaf in subclonal:
            if start <= pos < end and rng.random() > vaf:
                frag[pos - start] = ref_base

        frag = "".join(frag)
        r1 = frag[:read_len]
        r2 = revcomp(frag[-read_len:])
        reads_r1.append((f"read{i}", r1))
        reads_r2.append((f"read{i}", r2))

    return reads_r1, reads_r2


def write_fastq(path, reads):
    with open(path, "w") as fh:
        for name, seq in reads:
            qual = "I" * len(seq)
            fh.write(f"@{name}/1\n{seq}\n+\n{qual}\n")


def write_fasta(path, name, seq):
    with open(path, "w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(seq), 70):
            fh.write(seq[i:i + 70] + "\n")


def write_truth_vcf(path, contig, clonal, subclonal):
    with open(path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write(f"##contig=<ID={contig}>\n")
        fh.write('##INFO=<ID=VAF,Number=1,Type=Float,Description="True variant allele fraction">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for pos, ref_base, alt_base, vaf in clonal + subclonal:
            fh.write(f"{contig}\t{pos + 1}\t.\t{ref_base}\t{alt_base}\t.\tPASS\tVAF={vaf}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="tests/fixtures")
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    contig = "synthetic_chr1"
    ref = build_reference(rng)
    mutated, clonal, subclonal = introduce_variants(ref, rng)

    write_fasta(outdir / "ref.fa", contig, ref)
    write_truth_vcf(outdir / "truth.vcf", contig, clonal, subclonal)

    reads_r1, reads_r2 = simulate_reads(mutated, ref, subclonal, rng)
    write_fastq(outdir / "reads_R1.fastq", reads_r1)
    write_fastq(outdir / "reads_R2.fastq", reads_r2)

    total = len(clonal) + len(subclonal)
    print(f"Wrote {total} truth variants ({len(clonal)} clonal, {len(subclonal)} subclonal) "
          f"to {outdir / 'truth.vcf'}")
    print(f"Wrote {len(reads_r1)} read pairs to {outdir}")


if __name__ == "__main__":
    main()

