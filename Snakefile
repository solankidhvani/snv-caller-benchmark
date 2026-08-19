from pathlib import Path

configfile: "config.yaml"

REF = config["reference"]
R1 = config["reads_r1"]
R2 = config["reads_r2"]
SAMPLE = config["sample_name"]
OUTDIR = config["outdir"]
THREADS = config.get("threads", 4)

CALLERS = ["mutect2", "strelka2", "lofreq", "bcftools", "haplotypecaller"]

rule all:
    input:
        f"{OUTDIR}/benchmark_summary.csv"

# ---------------------------------------------------------------------------
# 0. Generate the synthetic fixture if it doesn't exist yet.
# Skipped automatically if you've pointed config.yaml at your own real data.
# ---------------------------------------------------------------------------

rule generate_fixture:
    output:
        ref=REF,
        r1=R1,
        r2=R2,
        truth=config["truth_vcf"]
    params:
        outdir=lambda wc: str(Path(REF).parent)
    shell:
        """
        python scripts/generate_fixture.py --outdir {params.outdir} --seed 7
        """

# ---------------------------------------------------------------------------
# 1. Reference indexing
# ---------------------------------------------------------------------------

rule index_reference:
    input:
        REF
    output:
        REF + ".bwt",
        REF + ".fai",
        REF.rsplit(".", 1)[0] + ".dict"
    shell:
        """
        bwa index {input}
        samtools faidx {input}
        gatk CreateSequenceDictionary -R {input}
        """

# ---------------------------------------------------------------------------
# 2. Align + sort + mark duplicates
# ---------------------------------------------------------------------------

rule align:
    input:
        ref=REF,
        r1=R1,
        r2=R2,
        idx=REF + ".bwt"
    output:
        bam=f"{OUTDIR}/align/{SAMPLE}.sorted.bam"
    threads: THREADS
    shell:
        """
        mkdir -p {OUTDIR}/align
        bwa mem -t {threads} -R '@RG\\tID:{SAMPLE}\\tSM:{SAMPLE}\\tPL:ILLUMINA' \
            {input.ref} {input.r1} {input.r2} \
            | samtools sort -@ {threads} -o {output.bam} -
        samtools index {output.bam}
        """

rule mark_duplicates:
    input:
        bam=f"{OUTDIR}/align/{SAMPLE}.sorted.bam"
    output:
        bam=f"{OUTDIR}/align/{SAMPLE}.dedup.bam",
        metrics=f"{OUTDIR}/align/{SAMPLE}.dedup.metrics.txt"
    shell:
        """
        gatk MarkDuplicates -I {input.bam} -O {output.bam} -M {output.metrics}
        samtools index {output.bam}
        """

# ---------------------------------------------------------------------------
# 3. BQSR
# For the synthetic fixture there's no public known-sites VCF, so we
# self-calibrate: call an initial variant set with HaplotypeCaller and
# feed that back in as "known sites". Swap in a real known-sites VCF
# (dbSNP, Mills indels, etc.) via config.yaml for real data.
# ---------------------------------------------------------------------------

rule initial_call_for_bqsr:
    input:
        ref=REF,
        bam=f"{OUTDIR}/align/{SAMPLE}.dedup.bam"
    output:
        vcf=f"{OUTDIR}/align/{SAMPLE}.initial.vcf.gz"
    shell:
        """
        gatk HaplotypeCaller -R {input.ref} -I {input.bam} -O {output.vcf}
        """

def known_sites_arg(wildcards):
    sites = config.get("known_sites", [])
    if sites:
        return " ".join(f"--known-sites {s}" for s in sites)
    return f"--known-sites {OUTDIR}/align/{SAMPLE}.initial.vcf.gz"

rule bqsr:
    input:
        ref=REF,
        bam=f"{OUTDIR}/align/{SAMPLE}.dedup.bam",
        known=(config.get("known_sites") or [f"{OUTDIR}/align/{SAMPLE}.initial.vcf.gz"])
    output:
        table=f"{OUTDIR}/align/{SAMPLE}.recal.table",
        bam=f"{OUTDIR}/align/{SAMPLE}.recal.bam"
    params:
        known=known_sites_arg
    shell:
        """
        gatk BaseRecalibrator -R {input.ref} -I {input.bam} {params.known} -O {output.table}
        gatk ApplyBQSR -R {input.ref} -I {input.bam} --bqsr-recal-file {output.table} -O {output.bam}
        samtools index {output.bam}
        """

# ---------------------------------------------------------------------------
# 4. Callers — every rule below reads the SAME recalibrated BAM.
# ---------------------------------------------------------------------------

rule call_mutect2:
    input:
        ref=REF,
        bam=f"{OUTDIR}/align/{SAMPLE}.recal.bam"
    output:
        vcf=f"{OUTDIR}/mutect2/calls.vcf.gz"
    shell:
        """
        mkdir -p {OUTDIR}/mutect2
        gatk Mutect2 -R {input.ref} -I {input.bam} -O {output.vcf}
        """

rule call_haplotypecaller:
    input:
        ref=REF,
        bam=f"{OUTDIR}/align/{SAMPLE}.recal.bam"
    output:
        vcf=f"{OUTDIR}/haplotypecaller/calls.vcf.gz"
    shell:
        """
        mkdir -p {OUTDIR}/haplotypecaller
        gatk HaplotypeCaller -R {input.ref} -I {input.bam} -O {output.vcf}
        """

rule call_bcftools:
    input:
        ref=REF,
        bam=f"{OUTDIR}/align/{SAMPLE}.recal.bam"
    output:
        vcf=f"{OUTDIR}/bcftools/calls.vcf.gz"
    shell:
        """
        mkdir -p {OUTDIR}/bcftools
        bcftools mpileup -f {input.ref} {input.bam} | bcftools call -mv -Oz -o {output.vcf}
        bcftools index -t {output.vcf}
        """

rule call_lofreq:
    input:
        ref=REF,
        fai=REF + ".fai",
        bam=f"{OUTDIR}/align/{SAMPLE}.recal.bam"
    output:
        vcf=f"{OUTDIR}/lofreq/calls.vcf.gz"
    shell:
        """
        mkdir -p {OUTDIR}/lofreq
        lofreq call -f {input.ref} -o {OUTDIR}/lofreq/calls.raw.vcf {input.bam}
        bgzip -f {OUTDIR}/lofreq/calls.raw.vcf
        bcftools index -t {OUTDIR}/lofreq/calls.raw.vcf.gz
        bcftools reheader -f {input.fai} -o {output.vcf} {OUTDIR}/lofreq/calls.raw.vcf.gz
        """

rule call_strelka2:
    input:
        ref=REF,
        bam=f"{OUTDIR}/align/{SAMPLE}.recal.bam"
    output:
        vcf=f"{OUTDIR}/strelka2/calls.vcf.gz"
    params:
        rundir=f"{OUTDIR}/strelka2/run"
    shell:
        """
        mkdir -p {OUTDIR}/strelka2
        rm -rf {params.rundir}
        mamba run -n strelka-env configureStrelkaGermlineWorkflow.py \
            --bam {input.bam} --referenceFasta {input.ref} --runDir {params.rundir}
        mamba run -n strelka-env {params.rundir}/runWorkflow.py -m local -j {THREADS}
        cp {params.rundir}/results/variants/variants.vcf.gz {output.vcf}
        """

# ---------------------------------------------------------------------------
# 5. Normalize every caller's VCF the same way before scoring
# ---------------------------------------------------------------------------

rule normalize:
    input:
        ref=REF,
        vcf=f"{OUTDIR}/{{caller}}/calls.vcf.gz"
    output:
        vcf=f"{OUTDIR}/{{caller}}/calls.norm.vcf"
    shell:
        """
        bcftools norm -f {input.ref} -m -both {input.vcf} -O v -o {output.vcf}
        """

# ---------------------------------------------------------------------------
# 6. Score all callers against the truth set
# ---------------------------------------------------------------------------

rule score:
    input:
        truth=config["truth_vcf"],
        calls=expand(f"{OUTDIR}/{{caller}}/calls.norm.vcf", caller=CALLERS)
    output:
        f"{OUTDIR}/benchmark_summary.csv"
    params:
        call_args=lambda wc, input: " ".join(f"{c}={v}" for c, v in zip(CALLERS, input.calls))
    shell:
        """
        python scripts/score_calls.py --truth {input.truth} --calls {params.call_args} --out {output}
        """
