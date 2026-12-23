#############################################
# Metagenome mapping + assembly + CAT
#############################################

import os

configfile: "config/config.yml"

wildcard_constraints:
    sample="[^/]+"

# -------------------------
# Global variables
# -------------------------
INPUT_FILE = config["input"]
OUTPUT_DIR = config["output"]
REF_DB = config["database"]["bwa_db"]
REFNAME = os.path.basename(REF_DB).split(".")[0]

os.system("chmod -R +x tools")

# -------------------------
# Parse sample sheet
# -------------------------
samp2path = {}

with open(INPUT_FILE) as f:
    for line in f:
        cols = line.strip().split()
        fwd = cols[0]
        rev = cols[1]
        sample = os.path.basename(fwd).split("_")[0]
        samp2path[sample] = {"fwd": fwd, "rev": rev}

# ensure log directories exist for LSF submission
for sample in samp2path.keys():
    os.makedirs(f"{OUTPUT_DIR}/mapping/{sample}/logs", exist_ok=True)
    os.makedirs(f"{OUTPUT_DIR}/assembly/{sample}/logs", exist_ok=True)
    os.makedirs(f"{OUTPUT_DIR}/cat/cat_ncbi/{sample}/logs", exist_ok=True)
    os.makedirs(f"{OUTPUT_DIR}/cat/cat_gtdb/{sample}/logs", exist_ok=True)

# =========================================================
# FINAL TARGETS
# =========================================================
rule all:
    input:
        expand(
            f"{OUTPUT_DIR}/cat/cat_gtdb/{{sample}}/{{sample}}_cat_gtdb_done.txt",
            sample=samp2path.keys()
        )

# =========================================================
# STEP 1: MAP READS
# =========================================================
rule map2ref:
    input:
        fwd=lambda wc: samp2path[wc.sample]["fwd"],
        rev=lambda wc: samp2path[wc.sample]["rev"]

    output:
        r1=f"{OUTPUT_DIR}/mapping/{{sample}}/{{sample}}_{REFNAME}_R1.fastq.gz",
        r2=f"{OUTPUT_DIR}/mapping/{{sample}}/{{sample}}_{REFNAME}_R2.fastq.gz"

    params:
        outpref=f"{OUTPUT_DIR}/mapping/{{sample}}/{{sample}}",
        db=REF_DB,
        type=config["database"]["type"],
        refname=REFNAME

    threads: 24

    conda:
        "envs/metamap_prop.yml"

    shell:
        """
        mkdir -p {OUTPUT_DIR}/mapping/{wildcards.sample}

        tools/map2ref_test.sh \
            -t {threads} \
            -i {input.fwd} \
            -n {input.rev} \
            -r {params.db} \
            -o {params.outpref} \
            -c {params.type} \
            -f {params.refname}
        """

# =========================================================
# STEP 2: ASSEMBLY + FILTER CONTIGS (>1kb)
# =========================================================
rule assembly:
    input:
        r1=f"{OUTPUT_DIR}/mapping/{{sample}}/{{sample}}_{REFNAME}_R1.fastq.gz",
        r2=f"{OUTPUT_DIR}/mapping/{{sample}}/{{sample}}_{REFNAME}_R2.fastq.gz"

    output:
        filtered=f"{OUTPUT_DIR}/assembly/{{sample}}/contigs_1kb.fasta"

    threads: 16

    conda:
        "envs/metamap_prop.yml"

    params:
        tmpdir=lambda wc: f"{OUTPUT_DIR}/assembly/{wc.sample}/spades_tmp"

    shell:
        """
        mkdir -p {OUTPUT_DIR}/assembly/{wildcards.sample}

        spades.py \
            --meta \
            -1 {input.r1} \
            -2 {input.r2} \
            --only-assembler \
            --phred-offset 33 \
            -t {threads} \
            -o {params.tmpdir}

        seqkit seq -m 1000 \
            {params.tmpdir}/contigs.fasta \
            > {output.filtered}

        rm -rf {params.tmpdir}
        """

# ========================================================
# STEP 3: CAT CLASSIFICATION GTDB
# ========================================================
rule cat_classification_gtdb:
    input:
        contigs=f"{OUTPUT_DIR}/assembly/{{sample}}/contigs_1kb.fasta"

    output:
        tax=f"{OUTPUT_DIR}/cat/cat_gtdb/{{sample}}/{{sample}}.contig2classification.txt",
        done=f"{OUTPUT_DIR}/cat/cat_gtdb/{{sample}}/{{sample}}_cat_gtdb_done.txt"

    params:
        outdir=f"{OUTPUT_DIR}/cat/cat_gtdb/{{sample}}"

    conda:
        "envs/metamap_prop.yml"

    shell:
        """
        rm -rf {params.outdir}
        mkdir -p {params.outdir}

        CAT_pack contigs \
            -c {input.contigs} \
            -d /lustre/scratch125/pam/software/cat_pack/20231120_CAT_gtdb/db \
            -t /lustre/scratch125/pam/software/cat_pack/20231120_CAT_gtdb/tax \
            -o {params.outdir}/{wildcards.sample} \
            -n 16

        touch {output.done}
        """
