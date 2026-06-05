#!/bin/bash
# ==========================================================
# Enhanced RNA-Seq Pipeline (Trim → Align → Count → QC)
# ==========================================================

# Load config
source /home/data/Script/config.sh

# Create required directories
mkdir -p "${result_dir}" "${fastqc_dir}" "${trimmomatic_dir}" \
         "${hisat2_dir}" "${samtools_dir}" "${featurecounts_dir}" "${index_dir}"

# ----------------------------------------------------------
# HISAT2 index build (if not exists)
# ----------------------------------------------------------
# HISAT2 index build (if not exists)
if [ ! -e "${index_dir}/index.1.ht2" ]; then
    echo " Building HISAT2 index..."
    "$hisat2_bin"/hisat2-build -p 12 "$genome_fa" "${index_dir}/index"
fi

# ----------------------------------------------------------
# Main loop over samples
# ----------------------------------------------------------
sed '1d' "$sample_file" | while IFS=$',' read -r SAMPLE READ1 READ2; do
    echo -e "\n=============================="
    echo "Processing sample: $SAMPLE"
    echo "=============================="

    # --- 1. FastQC on raw reads ---
    echo "Running FastQC (raw)..."
    fastqc --outdir "${fastqc_dir}" "$READ1" "$READ2"

    # --- 2. Trimmomatic ---
    trimmomatic_out_dir="${trimmomatic_dir}/${SAMPLE}"
    mkdir -p "$trimmomatic_out_dir"

    echo "Trimming adapters and low-quality bases..."
    java -jar "$trimmomatic_jar" PE -threads 12 -summary "${trimmomatic_out_dir}/${SAMPLE}_summary.txt" \
        "$READ1" "$READ2" \
        "${trimmomatic_out_dir}/${SAMPLE}_R_1.fastq" "${trimmomatic_out_dir}/${SAMPLE}_U_1.fastq" \
        "${trimmomatic_out_dir}/${SAMPLE}_R_2.fastq" "${trimmomatic_out_dir}/${SAMPLE}_U_2.fastq" \
        ILLUMINACLIP:"$trimmo_adapters":2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

    # --- Delete unpaired reads ---
    echo "Removing unpaired reads..."
    rm -f "${trimmomatic_out_dir}/${SAMPLE}_U_1.fastq" "${trimmomatic_out_dir}/${SAMPLE}_U_2.fastq"

    # --- Compress paired reads ---
    echo "Compressing trimmed paired reads..."
    gzip -f "${trimmomatic_out_dir}/${SAMPLE}_R_1.fastq"
    gzip -f "${trimmomatic_out_dir}/${SAMPLE}_R_2.fastq"

    # --- Count reads before and after trimming ---
    echo "Counting reads before/after trimming..."
    RAW=$(( $(zcat "$READ1" | wc -l) / 4 + $(zcat "$READ2" | wc -l) / 4 ))
    TRIM=$(( $(zcat "${trimmomatic_out_dir}/${SAMPLE}_R_1.fastq.gz" | wc -l) / 4 + $(zcat "${trimmomatic_out_dir}/${SAMPLE}_R_2.fastq.gz" | wc -l) / 4 ))
    echo -e "Sample\tRaw_Reads\tTrimmed_Reads" > "${trimmomatic_out_dir}/${SAMPLE}_readcounts.txt"
    echo -e "${SAMPLE}\t${RAW}\t${TRIM}" >> "${trimmomatic_out_dir}/${SAMPLE}_readcounts.txt"

    # --- 3. FastQC post-trimming ---
    trimmed_qc_dir="${trimmomatic_out_dir}/fastqc_trimmed"
    mkdir -p "$trimmed_qc_dir"
    fastqc --outdir "$trimmed_qc_dir" \
        "${trimmomatic_out_dir}/${SAMPLE}_R_1.fastq.gz" "${trimmomatic_out_dir}/${SAMPLE}_R_2.fastq.gz"

    # --- 4. HISAT2 alignment ---
echo "Aligning with HISAT2..."
"$hisat2_bin"/hisat2 -p 12 -x "${index_dir}/index" \
    -1 "${trimmomatic_out_dir}/${SAMPLE}_R_1.fastq.gz" \
    -2 "${trimmomatic_out_dir}/${SAMPLE}_R_2.fastq.gz" \
    -S "${hisat2_dir}/${SAMPLE}.sam" \
    --summary-file "${hisat2_dir}/${SAMPLE}_hisat2_summary.txt"

    # --- 5. Samtools sort + index ---
    echo "Sorting and indexing BAM..."
    "$samtools_bin" view -bS "${hisat2_dir}/${SAMPLE}.sam" | \
    "$samtools_bin" sort -o "${samtools_dir}/${SAMPLE}.sorted.bam"
    "$samtools_bin" index "${samtools_dir}/${SAMPLE}.sorted.bam"
    rm -f "${hisat2_dir}/${SAMPLE}.sam"

    # --- 6. Alignment stats ---
    "$samtools_bin" flagstat "${samtools_dir}/${SAMPLE}.sorted.bam" > "${samtools_dir}/${SAMPLE}_flagstat.txt"

done

# ----------------------------------------------------------
# 7. FeatureCounts
# ----------------------------------------------------------
echo "Running FeatureCounts..."
"$featureCounts_bin" -a "$gtf_file" -o "${featurecounts_dir}/all_samples_counts.txt" \
    -T 12 -p "${samtools_dir}"/*.sorted.bam

cut -f 1,7- "${featurecounts_dir}/all_samples_counts.txt" > "${featurecounts_dir}/Gene_Counts.txt"

# ----------------------------------------------------------
# 8. Gene Biotype Summary
# ----------------------------------------------------------
echo "Summarizing gene biotypes..."
awk -F'\t' 'NR>2 {print $1,$7}' OFS="\t" "${featurecounts_dir}/all_samples_counts.txt" > "${featurecounts_dir}/gene_counts.tmp"

awk -F'\t' '$3=="gene" {
    match($9, /gene "([^"]+)"/, g);
    match($9, /gene_biotype "([^"]+)"/, b);
    if(g[1]!="" && b[1]!="") print g[1]"\t"b[1];
}' "$gtf_file" > "${featurecounts_dir}/gene_biotypes.txt"

join -1 1 -2 1 <(sort "${featurecounts_dir}/gene_counts.tmp") <(sort "${featurecounts_dir}/gene_biotypes.txt") > "${featurecounts_dir}/gene_counts_with_biotype.txt"
awk '{biotype[$3]+=$2} END{for(b in biotype) print b,biotype[b]}' "${featurecounts_dir}/gene_counts_with_biotype.txt" > "${featurecounts_dir}/biotype_summary.txt"

# ----------------------------------------------------------
# 9. MultiQC summary
# ----------------------------------------------------------
echo "Generating MultiQC report..."
multiqc "${result_dir}" -o "${result_dir}/multiqc_report"

echo -e "\n Pipeline completed successfully."

