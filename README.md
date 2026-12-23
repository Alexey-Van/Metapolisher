# MetaPolisher

## Goal
To create and experimentally test a system for automated polishing of genome assemblies **MetaPolisher** based on CatBoostClassifier.

## Relevance
Existing automatic pipelines (Racon, Medaka, DeepPolisher, etc.) do not always correctly detect and fix structural variants (SV/SNV). This leads to false positive results and reduces the reliability of the final assembly.

**MetaPolisher** combines modern approaches to polishing, variant calling, genome annotation, and machine learning to obtain a genome with quality comparable to CHM13 while reducing human labor hours.

The development of such an approach will allow:
- To increase the accessibility and convenience of polishing.
- To accelerate the analysis process.
- To reduce the proportion of false positive changes in genome assemblies.  
This is especially relevant for **T2T** and **Pangenome** projects.

---

## Project Tasks
- Perform classification and annotation of the genome.  
- Collect and integrate a set of tools for variant detection and assembly error evaluation.  
- Combine datasets into a single table and perform classification using **CatBoost** (gradient boosting on decision trees).  
- Create a prototype of an automated pipeline in a reproducible environment (**Nextflow**).  
- Evaluate the effectiveness of the approach on benchmark data (**HG002, CHM13**) using metrics:
  - QV (Quality Value)  
  - k‑mer completeness  
  - false correction rate  
- Compare the results of the system with existing polishing methods.  

---

## Technologies and Tools
- **Variant calling & polishing**: Winnowmap, bwa-mem3, Parliament2, Sniffles, TandemMapper, DeepVariant, Jasmine, Iris  
- **Annotation**: Merqury, Liftoff, RepeatMasker, Flagger  
- **Machine Learning**: CatBoost  
- **Workflow orchestration**: Nextflow, Docker/Conda  
- **QC & benchmarking**: QUAST, Merqury, hap.py  

---

## Nextflow workflow

This section covers setup, input preparation, prediction, training, configuration, and output files. Run commands from the repository root so the relative paths below resolve as written.

### 1. Requirements and container setup

Install Nextflow with DSL2 support, Docker, and either Apptainer or Singularity. Make sure the Docker daemon is running. The local profile enables Docker. Build the workflow images once, and rebuild them after changing a Dockerfile:

```bash
bash scripts/build_container.sh
```

The build script also pulls the external DeepVariant, Pepper, and Flagger images, then exports all local and external images as `.sif` files to `scripts/containers/sif/`. It needs network access and a working Docker daemon. Set `SIF_DIR` to choose another output directory.

The local profile is configured for a large machine (up to 32 CPUs and 300 GB RAM per task). Adjust the `local` profile resource defaults in `scripts/nextflow.config` for a smaller host before running. The `slurm` profile selects the Slurm executor and tool-specific resources. It requires Docker and the built images to be accessible on compute nodes; clusters that require Apptainer/Singularity need site-specific container configuration.

### 2. Prepare input files

Every run requires paired WGS reads and at least one long-read input. Supply HiFi reads, ONT reads, or both:

| Inputs | Workflow routes |
| --- | --- |
| WGS + ONT | WGS alignment/calling plus ONT alignment and ONT-compatible callers/polishers |
| WGS + HiFi | WGS + HiFi alignment, hybrid DeepVariant, and HiFi-compatible tools |
| WGS + HiFi + ONT | Both long-read routes; callers use alignments for their matching platform |

`wgs`, `hifi`, and `ont` accept a FASTQ file, a glob, or a directory. WGS must be paired-end. File names must end in `_R1`/`_R2` or `_1`/`_2` before the FASTQ suffix; lane suffixes such as `_001` are supported. R1 and R2 must have matching sample and lane names. Multiple WGS lanes are merged before alignment; a single WGS pair goes directly to alignment without a merge task. Long-read files are passed together to their aligner. Provide data for one biological sample per run.

Examples of supported names:

```text
sample_R1_001.fastq.gz    sample_R2_001.fastq.gz
sample_R1_002.fastq.gz    sample_R2_002.fastq.gz
sample_1.fq.gz            sample_2.fq.gz
```

Create a FASTA index for each draft reference: `draft` in haploid mode or both `hap1` and `hap2` in diploid mode. Place each `.fai` beside its FASTA. For BGZF-compressed references (`.fa.gz`/`.fasta.gz`), also provide the matching `.gzi` beside the FASTA; the workflow stages both indexes for tools that need indexed access:

```bash
samtools faidx /data/draft.fa
samtools faidx /data/hap1.fa
samtools faidx /data/hap2.fa
```

For a compressed reference, create both indexes with samtools, for example:

```bash
samtools faidx /data/hap1.fa.gz
ls -l /data/hap1.fa.gz.fai /data/hap1.fa.gz.gzi
```

Training also needs a truth assembly. Use the draft as REF and the known correct assembly as QRY. SyRI works best when corresponding chromosomes have matching contig names, so make the reference and truth FASTA headers consistent. The truth FASTA does not need a `.fai`; the truth stage creates a task-local index for its staged REF.

### 3. Configure the run

Create a JSON params file. Use absolute paths for input files and models; quote paths and use JSON booleans (`true`/`false`). `wgs` is preferred over the legacy aliases `illumina` and `mgi`.

Common parameters:

| Parameter | Purpose |
| --- | --- |
| `workflow_mode` | `predict` or `train`; defaults to `predict` |
| `ploidy` | `haploid` (default) or `diploid` |
| `draft` | Haploid draft assembly; used as the REF for calling and training |
| `hap1`, `hap2` | Diploid draft haplotype assemblies; use these instead of `draft` |
| `wgs` | Paired WGS FASTQ file, glob, or directory; required in every mode |
| `hifi`, `ont` | HiFi and/or ONT FASTQ file, glob, or directory; at least one is required |
| `haplotype_reads` | Split reads by haplotype in diploid mode; defaults to `false`, sending original reads to both haplotype branches |
| `haplotyping_method` | Read assignment when `haplotype_reads` is `true`: `alignment` (default) or `piga` |
| `phase_vcf`, `phase_reference` | Required with `haplotype_reads: true` and `haplotyping_method: "piga"`; externally phased VCF and the exact FASTA coordinate reference it uses |
| `outdir` | Results directory; defaults to `results` |
| `ml_threshold` | Optional prediction threshold override from 0 to 1. By default, prediction uses the threshold that maximized F1 on the training validation split and was stored in the CatBoost model. |

Prediction model parameters:

| Ploidy | Parameters |
| --- | --- |
| Haploid or diploid | `ml_model`: one required CatBoost `.cbm` file. In diploid prediction, this same model is applied to both haplotypes. |

Training truth parameters:

| Ploidy | Parameters |
| --- | --- |
| Haploid | `truth_fasta`: known correct assembly corresponding to `draft` |
| Diploid | `truth_fasta_hap1` and `truth_fasta_hap2`, corresponding to `hap1` and `hap2` |

### 4. Run prediction

Example haploid prediction with WGS, HiFi, and ONT:

```json
{
  "workflow_mode": "predict",
  "ploidy": "haploid",
  "draft": "/data/draft.fa",
  "wgs": "/data/wgs/*.fastq.gz",
  "hifi": "/data/hifi/*.fastq.gz",
  "ont": "/data/ont/*.fastq.gz",
  "ml_model": "/models/metapolisher.cbm",
  "outdir": "results"
}
```

For HiFi-only or ONT-only runs, omit the other long-read parameter. To run the workflow:

```bash
nextflow run scripts/MetaPolisher.nf \
  -c scripts/nextflow.config \
  -profile local \
  -params-file params.json
```

Use `-resume` after a failed or interrupted run to reuse completed Nextflow tasks:

```bash
nextflow run scripts/MetaPolisher.nf \
  -c scripts/nextflow.config \
  -profile local \
  -params-file params.json \
  -resume
```

For a Slurm environment, replace `-profile local` with `-profile slurm` and add `-with-docker` if Docker is the runtime available on your compute nodes. The current container check uses the Docker CLI and expects the configured images to be available to compute nodes. Clusters that prohibit Docker need a site-specific Apptainer/Singularity setup and a matching container check.

#### Diploid prediction

Supply two draft haplotype assemblies instead of `draft`. By default, the workflow sends original WGS, HiFi, and ONT reads directly to both haplotype branches and aligns them to the matching assemblies. Set `haplotype_reads` to `true` to split reads by haplotype first. The workflow then runs caller/annotation and ML steps for hap1 and hap2. Both haplotypes are scored with the one model specified by `ml_model`.

#### PIGA-style read phasing

Set `haplotype_reads` to `true` and `haplotyping_method` to `piga` to start from the ordinary WGS and long-read FASTQs. The workflow maps WGS to `phase_reference`, calls candidate variants with DeepVariant, maps ONT (or HiFi when ONT is absent), phases those variants with WhatsHap, corrects the phase orientation against `phase_vcf`, then haplotags and splits WGS plus all supplied long-read FASTQs. This route runs in diploid mode and requires a phased anchor VCF in the same coordinate system as `phase_reference`, including matching contig names. Its phased allele order must agree with the `hap1`/`hap2` labels of the draft assemblies so the read groups align to the matching drafts.

```json
{
  "ploidy": "diploid",
  "hap1": "/data/hap1.fa",
  "hap2": "/data/hap2.fa",
  "wgs": ["/data/sample_R1.fastq.gz", "/data/sample_R2.fastq.gz"],
  "ont": "/data/sample_ont.fastq.gz",
  "haplotyping_method": "piga",
  "phase_reference": "/data/personal_reference.fa",
  "phase_vcf": "/piga/c6_draft_assembly/sample_assembly/sample/sample.personal.shapeit.vcf.gz"
}
```

PIGA's default sample-level phased VCF source is `c4_phase_snv/sample_vcf/{sample}/{sample}.shapeit.vcf.gz` (configurable in PIGA as `sample_phased_vcf`). Its draft-assembly workflow lifts that phase set to the personal reference as `c6_draft_assembly/sample_assembly/{sample}/{sample}.personal.shapeit.vcf.gz`; this lifted VCF is the switch-correction anchor to pass as `phase_vcf`. PIGA writes the corrected phase to `c6_draft_assembly/sample_assembly/{sample}/{sample}.personal.merge.phase.switch_correct.vcf.gz`, then the tagged BAM to `c6_draft_assembly/sample_assembly/{sample}/{sample}.ont.haplotagged.bam`. Use a VCF whose REF alleles and coordinates match the `phase_reference` FASTA you provide. For a compressed reference, place its `.fai` and `.gzi` beside the FASTA; for a compressed VCF, provide a BGZF-compressed `.vcf.gz`. MetaPolisher recreates the read-phasing steps; it does not consume PIGA's already-tagged BAM. Rebuild the alignment container after enabling the PIGA route so it includes WhatsHap.

Example diploid prediction:

```json
{
  "workflow_mode": "predict",
  "ploidy": "diploid",
  "hap1": "/data/hap1.fa",
  "hap2": "/data/hap2.fa",
  "wgs": "/data/wgs/*.fastq.gz",
  "hifi": "/data/hifi/*.fastq.gz",
  "ml_model": "/models/metapolisher.cbm",
  "outdir": "results"
}
```

Run with the same command, using this JSON as `params.json`. For example:

```bash
nextflow run scripts/MetaPolisher.nf \
  -c scripts/nextflow.config \
  -profile slurm \
  -params-file params.json \
  -resume
```

For training, use the same `hap1`/`hap2` and read parameters, and provide one matching truth FASTA per haplotype as shown below. HiFi is preferred by tools that accept either long-read type; NextPolish2 runs only when HiFi is supplied, while Pepper and Medaka run only when ONT is supplied.

### 5. Train a model

Training uses the same read and draft inputs as prediction, plus the known correct truth assembly. The workflow runs `my_scripts/truth_paftools_syri.sh` to align the truth FASTA to the draft REF with minimap2, SyRI, and paftools, then trains CatBoost from the enabled VCF callers and Flagger/Merqury annotations. Do not set `ml_model` for training.

Example haploid training params:

```json
{
  "workflow_mode": "train",
  "ploidy": "haploid",
  "draft": "/data/draft.fa",
  "truth_fasta": "/data/known_correct.fa",
  "wgs": "/data/wgs/*.fastq.gz",
  "ont": "/data/ont/*.fastq.gz",
  "outdir": "training_results"
}
```

Run it with the same Nextflow command, using the training params file. For diploid training, provide separate truth FASTAs for each haplotype:

```json
{
  "workflow_mode": "train",
  "ploidy": "diploid",
  "hap1": "/data/hap1.fa",
  "hap2": "/data/hap2.fa",
  "truth_fasta_hap1": "/data/truth_hap1.fa",
  "truth_fasta_hap2": "/data/truth_hap2.fa",
  "wgs": "/data/wgs/*.fastq.gz",
  "hifi": "/data/hifi/*.fastq.gz",
  "outdir": "training_results"
}
```

Diploid training currently writes one model for each haplotype under `ml_train/hap1/` and `ml_train/hap2/`. Prediction accepts only one `ml_model` path and applies that model to both haplotypes; choose the trained `.cbm` model you want to use. Training itself does not take `ml_model`. The workflow needs at least one enabled VCF-producing caller. For training, each class must have at least three candidate variants so the script can create stratified train, validation, and test splits.

### 6. Select tools and supply precomputed annotations

All tool flags default to `true`. Disable tools independently in the params JSON when they are not needed:

| Parameter | Tool/stage | Conditions or notes |
| --- | --- | --- |
| `run_deepvariant` | DeepVariant VCF calling | Uses WGS; with HiFi it uses hybrid calling |
| `run_pepper` | PEPPER VCF calling | Runs only with ONT |
| `run_original_t2t` | Original T2T VCF pipeline | Requires DeepVariant |
| `run_auto_polish` | Automated polishing | Uses HiFi when available, otherwise ONT |
| `run_nextpolish2` | NextPolish2 | Runs only with HiFi |
| `run_sniffles` | Sniffles SV calling | Runs separately for each supplied long-read platform |
| `run_cutesv` | cuteSV calling | Runs separately for each supplied long-read platform |
| `run_flagger` | Flagger BED annotation | If disabled, provide a precomputed BED |
| `run_merqury` | Merqury BED annotation | If disabled, provide a precomputed BED |
| `run_medaka` | Medaka polishing and VCF generation from its polished consensus | Runs only with ONT; its VCF is included in ML inputs |

Example: disable PEPPER, cuteSV, and Medaka:

```json
{
  "run_pepper": false,
  "run_cutesv": false,
  "run_medaka": false
}
```

The same booleans can be passed on the Nextflow command line, for example `--run_pepper false --run_cutesv false --run_medaka false`.

At least one applicable VCF-producing stage must remain enabled: DeepVariant, PEPPER with ONT, Original T2T, NextPolish2 with HiFi, Medaka with ONT, Sniffles, or cuteSV. `run_auto_polish` produces polishing output but does not add a VCF to the final ML feature set. If Flagger or Merqury is disabled, provide its BED because both tracks are used by the ML script:

```json
{
  "run_flagger": false,
  "flagger_bed": "/data/annotations/flagger.bed",
  "run_merqury": false,
  "merqury_bed": "/data/annotations/merqury.bed"
}
```

For diploid mode, use `flagger_bed_hap1`, `flagger_bed_hap2`, `merqury_bed_hap1`, and `merqury_bed_hap2` for separate tracks. A shared `flagger_bed` or `merqury_bed` can be used for both haplotypes. `run_original_t2t` cannot be enabled when `run_deepvariant` is false.

Precomputed BED files must use contig names and coordinates for the matching draft or haplotype REF. Keep the VCF-producing tools and BED annotation sources consistent between training and prediction where possible, so the model receives comparable feature columns.

During training, the workflow selects the threshold that maximizes F1 on the validation split and stores it in the `.cbm` model. Prediction reads that value automatically, so `ml_threshold` is normally omitted. Set `ml_threshold` (or `--ml_threshold` on the command line) only to override the stored threshold. Models trained before this behavior was added do not contain a validation threshold; retrain them or provide an explicit override.

### 7. Find and interpret results

The workflow writes under `outdir` (default `results/`):

| Output | Location |
| --- | --- |
| Prediction VCF and full variant feature table | `ml/<prefix>/<prefix>.ml.vcf` and `<prefix>.ml.variants.tsv` |
| Trained model, variant table, hyperparameter report | `ml_train/<prefix>/model_<prefix>.cbm`, `<prefix>.variants.tsv`, and `<prefix>_hyperparams.tsv` |
| Generated truth VCF and index | `truth_vcf/<prefix>/truth.vcf.gz` and `truth.vcf.gz.csi` |
| Intermediate caller, alignment, and annotation outputs | Tool-specific folders such as `deepvariant/`, `align/`, `flagger/`, and `merqury/` |
| Nextflow timeline, report, and trace | `timeline.html`, `report.html`, and `trace.txt` |

For example, haploid training with `outdir: "training_results"` creates `training_results/ml_train/haploid/model_haploid.cbm`. Diploid training creates `training_results/ml_train/hap1/model_hap1.cbm` and `training_results/ml_train/hap2/model_hap2.cbm`.

The prediction VCF contains probability-filtered SNVs; the variants TSV contains the full feature table used by ML. In training output, `model_<prefix>.cbm` is the CatBoost model. Keep the corresponding params file, model, and hyperparameter TSV together to make later prediction runs reproducible.

The container recipes pin the main tool versions: bwa-mem3 0.17.0, samtools/bcftools 1.25, minimap2 2.31, Winnowmap 2.03, Racon 1.5.0, Sniffles 2.8.1, cuteSV 2.1.4, Merqury 1.4.1, Merfin 1.1, NextPolish2 0.2.2, Medaka 2.2.2, SyRI 1.8.2, and k8 1.2. The external images are DeepVariant 1.10.0 and Flagger v1.2.1; Pepper uses r0.8.

---

## Quality Metrics
- **QV (Quality Value)** — assembly accuracy in the Phred scale  
- **k‑mer completeness** — completeness across the k‑mer spectrum  
- **False correction rate** — proportion of false corrections  

---

## Progress Checklist

- [x] Genome classification and annotation  
- [x] Integration of tools for variant calling and error evaluation  
- [x] Combining data into a single table  
- [x] Implementation of classification with CatBoost  
- [ ] Creation of a pipeline prototype in Nextflow  
- [ ] Testing on benchmark data (HG002, CHM13)  
- [ ] Calculation of quality metrics (QV, k‑mer completeness, false correction rate)  
- [ ] Comparison with existing polishing methods  
- [ ] Preparation of the final report and visualizations  
 

---


