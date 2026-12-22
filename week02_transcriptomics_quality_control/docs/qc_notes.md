# Week 2 — RNA-seq QC (*S. cerevisiae*)

- **Environment:** WSL2 (Ubuntu), Miniforge/Mamba, env `protbio`
- **Tools:** `FastQC v0.13.0`, `MultiQC v1.35`
- **Dataset:** 18 paired-end FASTQ files (9 samples: `SRR9336468`–`SRR9336476`, 1M reads each)
- **Key findings:** Peak quality at Q40, low 3' adapter content (~0.5–1.6% max), one minor overrepresented sequence (~0.019%), duplication rates 35.6–48.4% (consistent with RNA-seq subsets).
- **Decision:** Quality is sufficient to proceed; trimming (`fastp`) is optional.

## Commands executed

```bash
conda activate protbio
fastqc --version && multiqc --version
cd "/mnt/c/Users/User/Desktop/RNA-Seq_Sample_Files/RNA-Seq_Sample_Files"
mkdir -p fastqc_reports
fastqc -t 4 --outdir fastqc_reports/ *.fastq.gz
multiqc fastqc_reports/ -o multiqc_report/
ls fastqc_reports/*.zip | wc -l   # 18