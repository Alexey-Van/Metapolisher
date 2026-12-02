process MEDAKA {

    tag "medaka"

    container params.polishing_container

    publishDir "${params.outdir}/medaka", mode: 'copy'

    input:
        val ready
        path draft
        path reads, arity: '1..*'

    output:
        path "medaka.vcf", emit: vcf
        path "medaka_output/**", emit: medaka_results

    script:
    def read_args = reads.collect { it.toString() }.join(' ')

    """
    set -euo pipefail

    THREADS=${task.cpus}

    echo "[MEDAKA] Assembly: ${draft}"
    echo "[MEDAKA] ONT reads: ${reads}"
    echo "[MEDAKA] Threads: \${THREADS}"

    mkdir -p medaka_output

    for reads_file in ${read_args}; do
        case "\$reads_file" in
            *.gz) gzip -cd -- "\$reads_file" ;;
            *) cat -- "\$reads_file" ;;
        esac
    done > ont_reads.fastq

    medaka_consensus \
        -i ont_reads.fastq \
        -d ${draft} \
        -o medaka_output \
        -t \${THREADS}

    minimap2 \
        --cs \
        -cx asm5 \
        ${draft} \
        medaka_output/consensus.fasta \
        > medaka.paf

    sort -k6,6 -k8,8n medaka.paf > medaka.sorted.paf

    paftools.js call \
        -f ${draft} \
        medaka.sorted.paf \
        > medaka.vcf

    echo "[MEDAKA] Consensus and variant VCF finished"
    """
}
