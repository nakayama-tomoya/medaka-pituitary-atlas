#!/usr/bin/env bash
# P06: igv.js 用の参照配列を作る（NCBI から取得 → md5 確認 → chr1–24 に改名 → bgzip + faidx）。
# GitHub の1ファイル100 MB制限があるため、リポジトリには入れず GitHub Actions のビルド時に作る。
# usage: bash P06_reference_fasta.sh <outdir>   （samtools と bgzip が必要）
set -euo pipefail
OUT=${1:-site/genome/ref}
mkdir -p "$OUT"; cd "$OUT"
B=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/234/675/GCF_002234675.1_ASM223467v1
F=GCF_002234675.1_ASM223467v1_genomic.fna.gz
[ -f "$F" ] || curl -sSfLO "$B/$F"
curl -sSfL "$B/md5checksums.txt" | grep " ./$F$" | sed "s# ./# #" | md5sum -c -
curl -sSfLO "$B/GCF_002234675.1_ASM223467v1_assembly_report.txt"
# RefSeq 名 -> chr 名（assembled-molecule の 24 染色体のみ。chrMT と未配置スキャフォールドは除く）
awk -F'\t' '!/^#/ && $2=="assembled-molecule" && $1!="MT" {print $7"\tchr"$1}' \
  GCF_002234675.1_ASM223467v1_assembly_report.txt > rename.tsv
zcat "$F" | awk 'BEGIN{FS="\t"} NR==FNR{m[$1]=$2; next}
  /^>/{id=substr($1,2); split(id,a," "); keep=(a[1] in m); if(keep) print ">"m[a[1]]; next}
  keep{print}' rename.tsv - | bgzip -@2 > ASM223467v1_chr.fa.gz
samtools faidx ASM223467v1_chr.fa.gz
rm -f "$F" rename.tsv GCF_002234675.1_ASM223467v1_assembly_report.txt
ls -la
