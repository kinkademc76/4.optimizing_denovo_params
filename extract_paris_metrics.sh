#!/bin/bash
#SBATCH --partition=cas
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:55:00
#SBATCH --job-name=paris_extract
#SBATCH --mail-type=ALL
#SBATCH --mail-user=kinkade.mcmurray@wsu.edu
#SBATCH --output=/data/lab/storfer/contemp_dcopei/logs/extract_paris_metrics/%x_%j.out # Output file (stdout)
#SBATCH --error=/data/lab/storfer/contemp_dcopei/logs/extract_paris_metrics/%x_%j.err # Error file (stderr)
#SBATCH --workdir=/data/lab/storfer/contemp_dcopei/4.denovo_optim1.0

cd /data/lab/storfer/contemp_dcopei/data/full_rad_data/4.denovo_optim1.0/ || { echo "cd failed"; exit 1; }

OUT=paris_metrics1.0.tsv
TMP=paris_metrics.tmp
SKIP=skipped_runs.txt

echo -e "run\tm\tM\tn\tgenotyped_loci\tattempted_loci\tcov_mean\tcov_sd\tcov_min\tcov_max\tr_loci\tsnps_poplog\tpoly_loci\tsnps_sumstats\tloci_1snp\tloci_2snp\tloci_3snp\tloci_4snp\tloci_5plus_snp\tmax_snps_per_locus" > "$TMP.header"
: > "$TMP"
: > "$SKIP"

isnum() { [[ $1 =~ ^[0-9]+(\.[0-9]+)?$ ]]; }
orNA()  { if isnum "$1"; then echo "$1"; else echo "NA"; fi; }

for d in denovo_m*_M*_n*; do
  [ -d "$d" ] || continue

  # 1. Skip if required files are missing or empty
  missing=""
  for f in gstacks.log populations.sumstats.tsv; do
    [ -s "$d/$f" ] || missing="$missing $f"
  done
  if [ -n "$missing" ]; then
    echo -e "$d\tmissing:$missing" | tee -a "$SKIP" >&2
    continue
  fi

  # 2. m, M, n from the directory name
  if ! [[ $d =~ m([0-9]+)_M([0-9]+)_n([0-9]+) ]]; then
    echo -e "$d\tbad directory name" | tee -a "$SKIP" >&2
    continue
  fi
  m=${BASH_REMATCH[1]}; M=${BASH_REMATCH[2]}; n=${BASH_REMATCH[3]}

  # 3. gstacks.log
  attempted=$(grep -m1 "Attempted to assemble" "$d/gstacks.log" | sed -E 's/.*for ([0-9]+) loci.*/\1/')
  genotyped=$(grep -m1 "^Genotyped" "$d/gstacks.log" | sed -E 's/^Genotyped ([0-9]+) loci.*/\1/')
  covline=$(grep -m1 "effective per-sample coverage" "$d/gstacks.log")
  cov_mean=$(echo "$covline" | sed -E 's/.*mean=([0-9.]+)x.*/\1/')
  cov_sd=$(echo "$covline"   | sed -E 's/.*stdev=([0-9.]+)x.*/\1/')
  cov_min=$(echo "$covline"  | sed -E 's/.*min=([0-9.]+)x.*/\1/')
  cov_max=$(echo "$covline"  | sed -E 's/.*max=([0-9.]+)x.*/\1/')

  # 4. populations.log (r-filtered loci and variant sites). NA if absent or unparsed
  r_loci="NA"; snps_log="NA"
  if [ -s "$d/populations.log" ]; then
    kept=$(grep -m1 "^Kept" "$d/populations.log")
    r_loci=$(orNA "$(echo "$kept" | sed -E 's/^Kept ([0-9]+) loci.*/\1/')")
    snps_log=$(orNA "$(echo "$kept" | sed -E 's/.* ([0-9]+) variant sites remained.*/\1/')")
  fi

  # 5. sumstats: polymorphic loci, SNPs, SNPs-per-locus bins (one pass)
  ss=$(awk -F'\t' '
    /^#/ {next}
    { key=$1 "\t" $4
      if (!(key in seen)) { seen[key]=1; snps++; perloc[$1]++ } }
    END {
      for (l in perloc) { pl++; c=perloc[l]; if (c>mx) mx=c; if (c>=5) b5++; else b[c]++ }
      printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d", pl, snps, b[1], b[2], b[3], b[4], b5, mx
    }' "$d/populations.sumstats.tsv")

  poly=$(echo "$ss" | cut -f1)
  if ! isnum "$poly" || ! isnum "$genotyped" || ! isnum "$cov_mean"; then
    echo -e "$d\tunparsed gstacks or sumstats values" | tee -a "$SKIP" >&2
    continue
  fi

  echo -e "${d}\t${m}\t${M}\t${n}\t${genotyped}\t$(orNA "$attempted")\t${cov_mean}\t$(orNA "$cov_sd")\t$(orNA "$cov_min")\t$(orNA "$cov_max")\t${r_loci}\t${snps_log}\t${ss}" >> "$TMP"
done

# 6. Sort by m, M, n and write final table
{ cat "$TMP.header"; sort -t$'\t' -k2,2n -k3,3n -k4,4n "$TMP"; } > "$OUT"
rm -f "$TMP" "$TMP.header"

echo "Done. Rows written: $(($(wc -l < "$OUT") - 1)). Skipped: $(wc -l < "$SKIP")."
