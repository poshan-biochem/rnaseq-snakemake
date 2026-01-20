import pandas as pd
from pathlib import Path

configfile: "config.yaml"

# ---- samples ----
samples_df = pd.read_csv("samples.tsv", sep="\t")
SAMPLES = samples_df["sample"].astype(str).tolist()

# ---- paths (normalize) ----
FASTQ = str(Path(config["fastq_dir"]).expanduser().resolve())
OUT   = str(Path(config["outdir"]).expanduser().resolve())

# Precompute BAM list so featureCounts knows what to expect
BAMS = expand(f"{OUT}/star/{{sample}}.bam", sample=SAMPLES)

rule all:
    input:
        f"{OUT}/counts/counts.txt"

rule fastp:
    input:
        r1=lambda wc: f"{FASTQ}/{wc.sample}_1.fastq.gz",
        r2=lambda wc: f"{FASTQ}/{wc.sample}_2.fastq.gz"
    output:
        r1=temp(f"{OUT}/trimmed/{{sample}}_1.fq.gz"),
        r2=temp(f"{OUT}/trimmed/{{sample}}_2.fq.gz"),
        html=f"{OUT}/fastp/{{sample}}_fastp.html",
        json=f"{OUT}/fastp/{{sample}}_fastp.json"
    threads: config.get("threads", {}).get("fastp", 8)
    conda: "envs/fastp.yaml"
    log:
        "logs/fastp/{sample}.log"
    shell:
        """
        mkdir -p $(dirname {output.r1}) $(dirname {output.html}) $(dirname {log})
        fastp -i {input.r1} -I {input.r2} \
              -o {output.r1} -O {output.r2} \
              -h {output.html} -j {output.json} \
              -w {threads} \
              > {log} 2>&1
        """

rule star:
    input:
        r1=f"{OUT}/trimmed/{{sample}}_1.fq.gz",
        r2=f"{OUT}/trimmed/{{sample}}_2.fq.gz"
    output:
        bam=f"{OUT}/star/{{sample}}.bam",
        log_final=f"{OUT}/star/{{sample}}_Log.final.out",
        log_out=f"{OUT}/star/{{sample}}_Log.out",
        log_progress=f"{OUT}/star/{{sample}}_Log.progress.out"
    threads: config["threads"]["star"]
    conda: "envs/star.yaml"
    params:
        idx=config["references"]["star_index"],
        ram=config["star"]["sort_ram"],
        prefix=f"{OUT}/star/{{sample}}_"
    log:
        "logs/star/{sample}.log"
    shell:
        """
        mkdir -p $(dirname {output.bam}) $(dirname {log})
        STAR --genomeDir {params.idx} \
             --readFilesIn {input.r1} {input.r2} \
             --readFilesCommand zcat \
             --runThreadN {threads} \
             --outSAMtype BAM SortedByCoordinate \
             --limitBAMsortRAM {params.ram} \
             --outFileNamePrefix {params.prefix} \
             > {log} 2>&1

        mv {params.prefix}Aligned.sortedByCoord.out.bam {output.bam}
        """

rule featurecounts:
    input:
        bams=BAMS,
        gtf=config["references"]["gtf"]
    output:
        f"{OUT}/counts/counts.txt"
    threads: config["threads"]["featurecounts"]
    conda: "envs/featurecounts.yaml"
    params:
        stranded=config["featurecounts"]["stranded"],
        extra=config["featurecounts"].get("extra", "")
    log:
        "logs/featurecounts.log"
    shell:
        """
        mkdir -p {OUT}/counts logs
        featureCounts -T {threads} \
          -a {input.gtf} \
          -o {output} \
          -s {params.stranded} \
          {params.extra} \
          {input.bams} > {log} 2>&1
        """
