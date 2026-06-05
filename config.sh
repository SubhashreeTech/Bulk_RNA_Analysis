#!/bin/bash
###############################################################

# CONFIGURATION FILE — RNA-seq PIPELINE


###############################################################


# 1. CONSTANT TOOL PATHS

##############################
fastqc_bin="/home/data/Packages/FastQC/fastqc"
trimmomatic_jar="/home/data/Packages/Trimmomatic-0.39/trimmomatic-0.39.jar"
trimmo_adapters="/home/data/Packages/Trimmomatic-0.39/adapters/trimo_all_adapters.fa"
hisat2_bin="/home/data/Packages/hisat2-2.2.1-source/hisat2-2.2.1"
samtools_bin="/home/data/Packages/samtools-1.22.1/samtools"
featureCounts_bin="/home/data/Packages/subread-2.0.1-Linux-x86_64/bin/featureCounts"
qualimap_bin="/home/data/Packages/qualimap_v2.3/qualimap"
star_bin="/home/data/Packages/STAR-2.7.11b/bin/Linux_x86_64_static/STAR"
starfusion_dir="/home/data/Packages/STAR-Fusion.v1.13.0/"
ctat_lib_dir="/home/data/CNCI/CTAT_lib/ctat_genome_lib_build_dir"

##############################

# 2. CONSTANT REFERENCE PATHS

##############################
genome_fa="/Database/Transcriptomics_Reference/Genecode/Human/GRCh38.primary_assembly.genome.fa"
gtf_file="/Database/Transcriptomics_Reference/Genecode/Human/gencode.v49.basic.annotation.gtf"

##############################

# 3. CHANGEABLE PROJECT PATHS

##############################
project_name="Project1"
base_dir="/home/data/${project_name}"
result_dir="${base_dir}/Result"

# Subdirectories for results

fastqc_dir="${result_dir}/fastqc"
trimmomatic_dir="${result_dir}/trimmomatic"
hisat2_dir="${result_dir}/hisat2"
samtools_dir="${result_dir}/samtools"
featurecounts_dir="${result_dir}/featurecounts"
index_dir="${hisat2_dir}/index"
star_dir="${result_dir}/star"
starfusion_result_dir="${result_dir}/starfusion"

# Sample sheet (change per project)

sample_file="${base_dir}/${project_name}_samplesheet.csv" 



##############################

# 4. THREADS AND PARAMETERS

##############################
threads=32
memory=24G

###############################################################

# End of config

###############################################################

