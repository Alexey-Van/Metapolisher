process PIGA_ALIGN_WGS {
    tag "PIGA phase WGS"
    container params.mapping_container

    input:
        val ready
        path ref
        path ref_indexes, arity: '1..2'
        path reads_r1, arity: '1..*'
        path reads_r2, arity: '1..*'

    output:
        path "wgs.phase.bam", emit: bam
        path "wgs.phase.bam.bai", emit: bai

    script:
    def r1_args = reads_r1.collect { it.toString() }.join(' ')
    def r2_args = reads_r2.collect { it.toString() }.join(' ')
    """
    set -euo pipefail
    if [[ "${ref}" == *.gz ]]; then gzip -cd -- "${ref}" > phase_ref.fa; else cp -- "${ref}" phase_ref.fa; fi
    bwa-mem3 index phase_ref.fa
    for read_file in ${r1_args}; do
        case "\$read_file" in *.gz) gzip -cd -- "\$read_file" ;; *) cat -- "\$read_file" ;; esac
    done | gzip -c > wgs_R1.fastq.gz
    for read_file in ${r2_args}; do
        case "\$read_file" in *.gz) gzip -cd -- "\$read_file" ;; *) cat -- "\$read_file" ;; esac
    done | gzip -c > wgs_R2.fastq.gz
    bwa-mem3 mem -t ${task.cpus} phase_ref.fa wgs_R1.fastq.gz wgs_R2.fastq.gz \
        | samtools sort -@ ${task.cpus} -o wgs.phase.bam -
    samtools index wgs.phase.bam
    """
}

process PIGA_ALIGN_LONG {
    tag "PIGA phase $platform"
    container params.mapping_container

    input:
        val ready
        path ref
        path ref_indexes, arity: '1..2'
        path reads, arity: '1..*'
        val platform

    output:
        path "long.phase.bam", emit: bam
        path "long.phase.bam.bai", emit: bai

    script:
    def read_args = reads.collect { it.toString() }.join(' ')
    def preset = platform == 'ont' ? 'map-ont' : 'map-hifi'
    """
    set -euo pipefail
    if [[ "${ref}" == *.gz ]]; then gzip -cd -- "${ref}" > phase_ref.fa; else cp -- "${ref}" phase_ref.fa; fi
    for read_file in ${read_args}; do
        case "\$read_file" in *.gz) gzip -cd -- "\$read_file" ;; *) cat -- "\$read_file" ;; esac
    done | gzip -c > long_reads.fastq.gz
    minimap2 -t ${task.cpus} -ax ${preset} phase_ref.fa long_reads.fastq.gz \
        | samtools sort -@ ${task.cpus} -o long.phase.bam -
    samtools index long.phase.bam
    """
}

process PIGA_CALL_PHASE_VARIANTS {
    tag "PIGA WGS variant calls"
    container params.deepvariant_container

    input:
        val ready
        path ref
        path ref_indexes, arity: '1..2'
        path bam
        path bai

    output:
        path "phase_candidates.vcf.gz", emit: vcf
        path "phase_candidates.vcf.gz.tbi"

    script:
    """
    set -euo pipefail
    /opt/deepvariant/bin/run_deepvariant \
        --model_type=WGS \
        --ref=${ref} \
        --reads=${bam} \
        --output_vcf=phase_candidates.vcf.gz \
        --num_shards=${task.cpus}
    tabix -f phase_candidates.vcf.gz
    """
}

process PIGA_PHASE_AND_SWITCH_CORRECT {
    tag "PIGA WhatsHap phase and anchor"
    container params.mapping_container

    input:
        val ready
        path ref
        path ref_indexes, arity: '1..2'
        path candidate_vcf
        path anchor_vcf
        path long_bam
        path long_bai
        path correct_script

    output:
        path "phase.corrected.vcf.gz", emit: vcf
        path "phase.corrected.vcf.gz.tbi", emit: tbi

    script:
    """
    set -euo pipefail
    bcftools query -l ${anchor_vcf} > anchor.samples.txt
    if [ "\$(wc -l < anchor.samples.txt)" -ne 1 ]; then
        echo "ERROR: phase_vcf must contain exactly one sample" >&2
        exit 1
    fi
    bcftools reheader -s anchor.samples.txt -o candidates.renamed.vcf.gz ${candidate_vcf}
    bcftools view -f PASS -i 'GQ>20' -m 2 -M 2 -v snps candidates.renamed.vcf.gz \
        | bcftools norm -f ${ref} -m -any -Oz -o candidates.filtered.vcf.gz
    tabix -f candidates.filtered.vcf.gz
    bcftools norm -f ${ref} -m -any -Oz -o anchor.normalized.vcf.gz ${anchor_vcf}
    tabix -f anchor.normalized.vcf.gz
    bcftools merge -m none --force-sample candidates.filtered.vcf.gz anchor.normalized.vcf.gz \
        | awk -v OFS='\\t' '{if(substr(\$0,1,2)=="##") print \$0; else if(substr(\$0,1,1)=="#") print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,\$9,\$10; else {split(\$10,a,":"); split(\$11,b,":"); if(b[1]=="./." || b[1]==".|.") print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,\$9,\$10; else print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,\$9,\$11}}' \
        | bgzip -c > phase_input.vcf.gz
    tabix -f phase_input.vcf.gz
    whatshap phase --ignore-read-groups --reference ${ref} \
        --output phased.vcf phase_input.vcf.gz ${long_bam}
    bgzip -c phased.vcf > phased.vcf.gz
    tabix -f phased.vcf.gz
    python3 ${correct_script} \
        --phased phased.vcf.gz \
        --anchor ${anchor_vcf} \
        --output phase.corrected.vcf.gz
    tabix -f phase.corrected.vcf.gz
    """
}

process PIGA_HAPLOTAG_SPLIT_LONG {
    tag "PIGA haplotag $label"
    container params.mapping_container

    input:
        val ready
        path ref
        path ref_indexes, arity: '1..2'
        path phased_vcf
        path phased_vcf_index
        path bam
        path bai
        path reads, arity: '1..*'
        path splitter
        val label

    output:
        tuple val("hap1"), path("hap1.fastq.gz"), emit: hap1
        tuple val("hap2"), path("hap2.fastq.gz"), emit: hap2
        path "**"

    script:
    def read_args = reads.collect { it.toString() }.join(' ')
    """
    set -euo pipefail
    whatshap haplotag --ignore-read-groups --reference ${ref} \
        --output tagged.bam ${phased_vcf} ${bam}
    python3 ${splitter} --bam tagged.bam --reads ${read_args} --out-prefix reads
    mv reads.hap1.fastq.gz hap1.fastq.gz
    mv reads.hap2.fastq.gz hap2.fastq.gz
    """
}

process PIGA_HAPLOTAG_SPLIT_WGS {
    tag "PIGA haplotag WGS"
    container params.mapping_container

    input:
        val ready
        path ref
        path ref_indexes, arity: '1..2'
        path phased_vcf
        path phased_vcf_index
        path bam
        path bai
        path reads_r1, arity: '1..*'
        path reads_r2, arity: '1..*'
        path splitter

    output:
        tuple val("hap1"), path("hap1.R1.fastq.gz"), path("hap1.R2.fastq.gz"), emit: hap1
        tuple val("hap2"), path("hap2.R1.fastq.gz"), path("hap2.R2.fastq.gz"), emit: hap2
        path "**"

    script:
    def r1_args = reads_r1.collect { it.toString() }.join(' ')
    def r2_args = reads_r2.collect { it.toString() }.join(' ')
    """
    set -euo pipefail
    whatshap haplotag --ignore-read-groups --reference ${ref} \
        --output tagged.bam ${phased_vcf} ${bam}
    python3 ${splitter} --bam tagged.bam --r1 ${r1_args} --r2 ${r2_args} --out-prefix reads
    mv reads.hap1.R1.fastq.gz hap1.R1.fastq.gz
    mv reads.hap1.R2.fastq.gz hap1.R2.fastq.gz
    mv reads.hap2.R1.fastq.gz hap2.R1.fastq.gz
    mv reads.hap2.R2.fastq.gz hap2.R2.fastq.gz
    """
}
