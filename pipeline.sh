#!/usr/bin/env bash
set -euo pipefail

WORKDIR=${WORKDIR:-"$HOME/NGS/zachet"}
OUTDIR=${OUTDIR:-"$WORKDIR/pipeline_output"}
MAIN_ENV=${MAIN_ENV:-ngs_zachet}
GATK_ENV=${GATK_ENV:-gatk_java17}
PLATYPUS_ENV=${PLATYPUS_ENV:-platypus}
VCF_ENV=${VCF_ENV:-giab_benchmark}
GATK_JAR=${GATK_JAR:-"$HOME/NGS/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar"}
RUN_BENCHMARK=${RUN_BENCHMARK:-1}
REF="$WORKDIR/reference/GCF_000001405.13_GRCh37_genomic.fna"
INDEX="$WORKDIR/reference/GRCh37_sr.mmi"
BED="$WORKDIR/reference/nextera_targets_refseq.bed"
ADAPTERS="$WORKDIR/reference/nextera_adapters.fa"
DBSNP="$WORKDIR/reference/known_sites/dbsnp_138.refseq_checked_v2.vcf.gz"
MILLS="$WORKDIR/reference/known_sites/Mills_and_1000G.refseq_fixed.vcf.gz"
TRUTH="$WORKDIR/reference/giab/HG001_GRCh37_v4.2.1_refseq.vcf.gz"
CONF="$WORKDIR/reference/giab/regions/nextera_giab_intersection.bed"
MAPPING="$WORKDIR/reference/b37_to_refseq.tsv"

need() { [[ -s "$1" ]] || { printf 'Нет файла или файл пуст: %s\n' "$1" >&2; exit 1; }; }
runmain() { conda run --no-capture-output -n "$MAIN_ENV" "$@"; }
runvcf() { conda run --no-capture-output -n "$VCF_ENV" "$@"; }
gatk_java() { conda run --no-capture-output -n "$GATK_ENV" java -Xmx16g "-Djava.io.tmpdir=$OUTDIR/tmp" -jar "$GATK_JAR" "$@"; }

command -v conda >/dev/null || { echo 'Conda не найдена в PATH' >&2; exit 1; }
[[ "$RUN_BENCHMARK" == 0 || "$RUN_BENCHMARK" == 1 ]] || { echo 'RUN_BENCHMARK должен быть 0 или 1' >&2; exit 1; }
[[ ! -e "$OUTDIR" ]] || { printf 'Папка результатов уже существует: %s\nЗадайте новый OUTDIR.\n' "$OUTDIR" >&2; exit 1; }
for path in "$REF" "$REF.fai" "${REF%.*}.dict" "$INDEX" "$BED" "$ADAPTERS" "$DBSNP" "$DBSNP.tbi" "$MILLS" "$MILLS.tbi" "$MAPPING" "$GATK_JAR"; do need "$path"; done
for lane in L001 L002; do
  for read in R1 R2; do need "$WORKDIR/raw_data/${lane}_${read}_001.fastq.gz"; done
done
if [[ "$RUN_BENCHMARK" == 1 ]]; then need "$TRUTH"; need "$TRUTH.tbi"; need "$CONF"; fi

mkdir -p "$OUTDIR"/{trimmed,mapping,variants,tmp,logs,qc/{fastqc_raw,fastqc_trimmed,fastp,bbduk,qualimap,markduplicates,bqsr,variants,giab,multiqc}}
printf 'Начало анализа: %s\nРезультаты: %s\n' "$(date -Is)" "$OUTDIR"
cd "$WORKDIR"

for lane in L001 L002; do
  r1="$WORKDIR/raw_data/${lane}_R1_001.fastq.gz"
  r2="$WORKDIR/raw_data/${lane}_R2_001.fastq.gz"
  t1="$OUTDIR/trimmed/${lane}_R1_trimmed.fastq.gz"
  t2="$OUTDIR/trimmed/${lane}_R2_trimmed.fastq.gz"
  runmain fastqc -t 4 --outdir "$OUTDIR/qc/fastqc_raw" "$r1" "$r2"
  runmain bbduk.sh in1="$r1" in2="$r2" out1="$t1" out2="$t2" \
    ref="$ADAPTERS" ktrim=r k=23 mink=11 hdist=1 tpe tbo \
    qtrim=r trimq=20 minlen=50 threads=4 \
    stats="$OUTDIR/qc/bbduk/${lane}_adapter_stats.txt" 2> "$OUTDIR/qc/bbduk/${lane}.log"
  runmain fastqc -t 4 -o "$OUTDIR/qc/fastqc_trimmed" "$t1" "$t2"
  for stage in raw trimmed; do
    if [[ "$stage" == raw ]]; then a="$r1"; b="$r2"; else a="$t1"; b="$t2"; fi
    runmain fastp -i "$a" -I "$b" -A -Q -L -G --stdout -w 8 \
      -h "$OUTDIR/qc/fastp/${lane}_${stage}.html" \
      -j "$OUTDIR/qc/fastp/${lane}_${stage}.json" > /dev/null
  done
  rg="@RG\\tID:NIST7035.${lane}\\tSM:HG001\\tLB:NIST7035\\tPL:ILLUMINA\\tPU:${lane}"
  runmain minimap2 -ax sr -t 4 -R "$rg" "$INDEX" "$t1" "$t2" \
    2> "$OUTDIR/logs/minimap2_${lane}.log" |
    runmain samtools sort -@ 2 -o "$OUTDIR/mapping/NIST7035_${lane}.bam" -
  runmain samtools index -@ 2 "$OUTDIR/mapping/NIST7035_${lane}.bam"
  runmain samtools flagstat -@ 2 "$OUTDIR/mapping/NIST7035_${lane}.bam" \
    > "$OUTDIR/qc/variants/${lane}.flagstat.txt"
done

runmain samtools merge -@ 8 -o "$OUTDIR/mapping/NIST7035_merged.bam" \
  "$OUTDIR/mapping/NIST7035_L001.bam" "$OUTDIR/mapping/NIST7035_L002.bam"
runmain samtools index -@ 8 "$OUTDIR/mapping/NIST7035_merged.bam"
gatk_java MarkDuplicates -I "$OUTDIR/mapping/NIST7035_merged.bam" \
  -O "$OUTDIR/mapping/NIST7035_markdup.bam" \
  -M "$OUTDIR/qc/markduplicates/NIST7035_metrics.txt" \
  --TMP_DIR "$OUTDIR/tmp" --CREATE_INDEX true
runmain samtools quickcheck -v "$OUTDIR/mapping/NIST7035_markdup.bam"
runmain qualimap bamqc -bam "$OUTDIR/mapping/NIST7035_markdup.bam" \
  -gff "$BED" -outdir "$OUTDIR/qc/qualimap" -nt 8 --java-mem-size=16G

gatk_java BaseRecalibrator -R "$REF" -I "$OUTDIR/mapping/NIST7035_markdup.bam" \
  -L "$BED" --known-sites "$DBSNP" --known-sites "$MILLS" \
  -O "$OUTDIR/qc/bqsr/before.table"
gatk_java ApplyBQSR -R "$REF" -I "$OUTDIR/mapping/NIST7035_markdup.bam" \
  --bqsr-recal-file "$OUTDIR/qc/bqsr/before.table" \
  -O "$OUTDIR/mapping/NIST7035_recal.bam" --create-output-bam-index true
runmain samtools quickcheck -v "$OUTDIR/mapping/NIST7035_recal.bam"
gatk_java BaseRecalibrator -R "$REF" -I "$OUTDIR/mapping/NIST7035_recal.bam" \
  -L "$BED" --known-sites "$DBSNP" --known-sites "$MILLS" \
  -O "$OUTDIR/qc/bqsr/after.table"
gatk_java AnalyzeCovariates -before "$OUTDIR/qc/bqsr/before.table" \
  -after "$OUTDIR/qc/bqsr/after.table" -plots "$OUTDIR/qc/bqsr/comparison.pdf"

regions=$(awk '$1 ~ /^([1-9]|1[0-9]|2[0-2]|X|Y)$/ {print $2}' "$MAPPING" | paste -sd ',' -)
[[ $(awk -F, '{print NF}' <<< "$regions") == 24 ]] || { echo 'Ожидалось 24 основные хромосомы' >&2; exit 1; }
conda run --no-capture-output -n "$PLATYPUS_ENV" platypus callVariants \
  --bamFiles="$OUTDIR/mapping/NIST7035_recal.bam" --refFile="$REF" \
  --regions="$regions" --output="$OUTDIR/variants/raw.vcf" \
  --logFileName="$OUTDIR/logs/platypus.log" --nCPU=16

awk 'BEGIN {FS=OFS="\t"} NR==FNR {c=c "##contig=<ID=" $1 ",length=" $2 ">\n"; next} /^##contig=/ {has=1} /^#CHROM/ {if (!has) printf "%s",c} {print}' \
  "$REF.fai" "$OUTDIR/variants/raw.vcf" > "$OUTDIR/variants/with_contigs.vcf"
runvcf bcftools sort -T "$OUTDIR/tmp/bcftools" -Oz \
  -o "$OUTDIR/variants/raw.sorted.vcf.gz" "$OUTDIR/variants/with_contigs.vcf"
runvcf bcftools index -t "$OUTDIR/variants/raw.sorted.vcf.gz"
runvcf bcftools view -f PASS -Oz -o "$OUTDIR/variants/pass.vcf.gz" "$OUTDIR/variants/raw.sorted.vcf.gz"
runvcf bcftools index -t "$OUTDIR/variants/pass.vcf.gz"
runvcf bcftools stats "$OUTDIR/variants/raw.sorted.vcf.gz" > "$OUTDIR/qc/variants/raw.stats.txt"
runvcf bcftools stats "$OUTDIR/variants/pass.vcf.gz" > "$OUTDIR/qc/variants/pass.stats.txt"

if [[ "$RUN_BENCHMARK" == 1 ]]; then
  autosomes=$(awk '$1 ~ /^([1-9]|1[0-9]|2[0-2])$/ {print $2}' "$MAPPING" | paste -sd ',' -)
  [[ $(awk -F, '{print NF}' <<< "$autosomes") == 22 ]] || { echo 'Ожидалось 22 аутосомы' >&2; exit 1; }
  conda run --no-capture-output -n "$VCF_ENV" hap.py "$TRUTH" "$OUTDIR/variants/raw.sorted.vcf.gz" \
    -f "$CONF" -r "$REF" -l "$autosomes" -o "$OUTDIR/qc/giab/NIST7035_full" \
    --threads 16 --scratch-prefix "$OUTDIR/tmp"
fi

cat > "$OUTDIR/qc/multiqc_config.yaml" <<'EOF'
use_filename_as_sample_name:
  - fastp
fn_clean_sample_names: false
EOF
runmain multiqc "$OUTDIR/qc/fastqc_raw" "$OUTDIR/qc/fastqc_trimmed" \
  "$OUTDIR/qc/fastp" "$OUTDIR/qc/bbduk" "$OUTDIR/qc/qualimap" \
  "$OUTDIR/qc/markduplicates" "$OUTDIR/qc/bqsr" "$OUTDIR/qc/variants" \
  "$OUTDIR/qc/giab" -c "$OUTDIR/qc/multiqc_config.yaml" -o "$OUTDIR/qc/multiqc"
printf 'Анализ завершён: %s\n' "$(date -Is)"
