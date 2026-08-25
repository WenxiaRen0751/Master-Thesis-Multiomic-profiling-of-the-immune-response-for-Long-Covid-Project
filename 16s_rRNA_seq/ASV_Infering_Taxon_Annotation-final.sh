#!/usr/bin/env bash
# ==============================================================================
# Title: ASV Inference and Taxonomic Annotation Pipeline (16S rRNA)
# Author: Wenxia Ren
# Project: Master Thesis Project, Karolinska Institutet

# Description:
# End-to-end QIIME2 pipeline for processing paired-end 16S rRNA amplicon sequencing data (V3-V4 region) into ASV tables with taxonomic annotation.
# Covers raw read QC, primer/adapter trimming, DADA2 denoising, training of a custom V3-V4 region-specific naive Bayes classifier from the SILVA 138.2
# full-length reference database, taxonomy assignment, and downstream filtering (mitochondria/chloroplast/unassigned, low-abundance ASVs).

# Environment:
# QIIME2 2026.1 (conda env: qiime2-2026.1)
# Reference: SILVA 138.2 (full-length; V3-V4 region extracted in silico)

# Workflow overview (see SECTION anchors below for line numbers):
# 1. Env setting: create/activate QIIME2 conda env
# 2. Reads checking: count raw reads per sample, flag samples below the 10,000-read minimum threshold for exclusion
# 3. Trimming primers and adapters: cutadapt, 1st + 2nd pass
# 4. Checking trimming results
# 5. Building manifest file: QIIME2 fastq manifest 
# 6. QC of trimmed fastq files
# 7. QIIME2 import & ASV inference: import, quality filter, demux summarize, DADA2 denoise -> ASV table
# 8. SILVA reference & classifier: download SILVA 138.2, preprocess, training, length/taxonomy filtering, dereplication, extract V3-V4 region, train custom naive Bayes classifier
# 9. Taxonomy annotation: classify-sklearn against custom classifier
# 10. Export taxonomy
# 11. Filter mitochondria/chloroplast/unassigned reads
# 12. Filter low-abundance ASVs
# 13. Taxa barplot
# 14. statistical analysis: alpha/beta diversity, PERMANOVA, PCoA in R

# Inputs:
# Demultiplexed paired-end fastq.gz files
# manifest file
# primer sequences (341F/805R)
# 341-fw primer sequence 16S V3/V4 without overhangs: CCTACGGGNGGCWGCAG
# 805-re primer sequence 16S V3/V4 without overhangs: GACTACHVGGGTATCTAATCC
# adaptor used at NGI,fw: CAAGCAGAAGACGGCATACGAGAT
# adaptor used at NGI,re: AATGATACGGCGACCACCGAGATCTACAC

# Outputs:
# Filtered feature table (seqs-filtered.qza) + representative sequences
# Taxonomy annotation table

# Notes:
# Samples P38114_130 and P38114_146 excluded (raw reads < 10,000 threshold) after reads checking step.
# Samples P38114_137, P38114_138, P38114_139 excluded post-denoising based on non-chimeric read counts (see Reads Checking section for detail)
# =============================================================================

// SECTION env setting
// NOTE - env, folder, input files
# env setting
CONDA_SUBDIR=osx-64 conda env create \
  --name qiime2-2026.1 \
  --file https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2026.1/amplicon/released/qiime2-amplicon-macos-latest-conda.yml
conda activate qiime2-2026.1
conda config --env --set subdir osx-64
# folder setting and input files
basepath="/Users/wenxia.ren/Documents/16SrRNA"
# the ending symbol of the section
// !SECTION

// SECTION Reads Checking
gzcat P38114_101_S1_L001_R1_001.fastq.gz | awk 'NR%4==2' | head -10
# Reads Checking
# Minimum: 10,000 reads, Recommended: 50,000 reads
# count reads for all samples
manifest_file="$basepath/rawdata/fastq_data/fq-manifest-all.tsv"
reads_log_file="$basepath/rawdata/reads_sum.txt"
# write header
echo -e "Sample_ID\tR1_reads\tR2_reads" > "$reads_log_file"
# skip the header
tail -n +2 "$manifest_file" | while IFS=$'\t' read -r sample_id r1 r2; do
    echo "Processing: $sample_id"
    r1_count=$(gzcat "$r1" | paste - - - - | wc -l)
    r2_count=$(gzcat "$r2" | paste - - - - | wc -l)
    echo -e "${sample_id}\t${r1_count}\t${r2_count}" | tee -a "$reads_log_file"
done
"""
for sample "P38114_130", its reads is 3730, < 10000 reads, will not do through the next processing
for sample "P38114_146", its reads is 8787, < 10000 reads, will not do through the next processing
P38114_137: 58390
P38114_138: 47544
P38114_139: 90507
based on the non-chimeric, I decided to rm the P38114_138, P38114_139, 137 samples
"""
// !SECTION

// SECTION trimming primers and adapters
# "--match-read-wildcards" allow for the presence of ambiguous bases in the primer sequences, which can occur due to natural variation in the target region or sequencing errors.
# gzcat P38114_101_S1_L001_R1_001.fastq.gz | awk 'NR%4==2' | grep --color=always "CCTACGGG[ATCG]GGC[AT]GCAG"
// NOTE -  trim primer and adaptor for the 1st time
#################################### Primer sequences and adatpers were trimmed using the cutadapt plugin in QIIME2 prior to analysis #####################
# trim primer and adaptor
trimmed_output="$basepath/trimmed"
manifest_file="$basepath/rawdata/fastq_data/fq-manifest-all.tsv"
log_file="$basepath/trimmed/cutadapt_log.txt"
# skip the header
# there is heterogeneity spacers, so use --match-read-wildcards
tail -n +2 "$manifest_file" | while IFS=$'\t' read -r sample_id r1 r2; do
    echo "Processing: $sample_id" | tee -a "$log_file"
    sample_num=$(echo "$sample_id" | grep -oE '[0-9]{2}$')
    cutadapt \
        -g CCTACGGGNGGCWGCAG \
        -G GACTACHVGGGTATCTAATCC \
        -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
        -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
        --discard-untrimmed \
        --match-read-wildcards \
        --minimum-length 100 \
        --error-rate 0.1 \
        -j 8 \
        -o "${trimmed_output}/${sample_id}_S${sample_num}_L001_R1_001_trimmed.fastq.gz" \
        -p "${trimmed_output}/${sample_id}_S${sample_num}_L001_R2_001_trimmed.fastq.gz" \
        "$r1" "$r2" 2>&1 | tee -a "$log_file"
done
#################################### based on those results, customize the --error-rate for samples ####################################
// NOTE - trim primer and adaptor for the 2nd time
# remove the old files
rm $basepath/trimmed/*.fastq.gz
# --error-rate 0.2 for sample_list_1
# --error-rate 0.15 for sample_list_1
# skipping with skip_list="P38114_130 P38114_146"
# its expected that over 95% reads are with adaptor, indicating most of the reads are 16s amplicon, so add the "--discard-untrimmed"
# heterogeneity spacers
trimmed_output="$basepath/trimmed"
manifest_file="$basepath/rawdata/fastq_data/fq-manifest-all.tsv"
log_file="$basepath/trimmed/cutadapt_log.txt"
skip_list="P38114_130 P38114_146"
sample_list_1="P38114_139 P38114_138 P38114_137 P38114_103 P38114_143 P38114_121 P38114_144 P38114_111"
sample_list_2="P38114_141 P38114_131 P38114_113 P38114_106 P38114_124 P38114_120 P38114_147 P38114_117 P38114_119 P38114_126 P38114_122 P38114_112 P38114_136"
# trying using as lower error rate as possible to have the higher 
tail -n +2 "$manifest_file" | while IFS=$'\t' read -r sample_id r1 r2; do
    sample_num=$(echo "$sample_id" | grep -oE '[0-9]{2}$')
    if [[ " $skip_list " == *" $sample_id "* ]]; then
        echo "SKIPPING: $sample_id (low reads)" | tee -a "$log_file"
        continue
    elif [[ " $sample_list_1 " == *" $sample_id "* ]]; then
        error_rate=0.2
    elif [[ " $sample_list_2 " == *" $sample_id "* ]]; then
        error_rate=0.15
    else
        error_rate=0.1
    fi
    echo "Processing: $sample_id (error-rate: $error_rate)" | tee -a "$log_file"
    cutadapt \
        -g CCTACGGGNGGCWGCAG \
        -G GACTACHVGGGTATCTAATCC \
        -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
        -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
        --match-read-wildcards \
        --discard-untrimmed \
        --minimum-length 100 \
        --error-rate $error_rate \
        -j 10 \
        -o "${trimmed_output}/${sample_id}_S${sample_num}_L001_R1_001_trimmed.fastq.gz" \
        -p "${trimmed_output}/${sample_id}_S${sample_num}_L001_R2_001_trimmed.fastq.gz" \
        "$r1" "$r2" 2>&1 | tee -a "$log_file"
done
// !SECTION

// SECTION checking the trimming results
// NOTE - reformating the triming result
# more readable for the output 
python3 << 'EOF' > /Users/wenxia.ren/Documents/16SrRNA/trimmed/cutadapt_summary.tsv
import re
log_file = "/Users/wenxia.ren/Documents/16SrRNA/trimmed/cutadapt_log.txt"
samples = []
current = {}
with open(log_file) as f:
    for line in f:
        line = line.strip()
        if line.startswith("Processing:"):
            if current:
                samples.append(current)
            current = {"Sample": line.split("Processing:")[-1].strip()}
        elif "Read 1 with adapter:" in line:
            m = re.search(r"([\d,]+)\s+\(([\d.]+)%\)", line)
            if m:
                current["R1_with_adapter"] = m.group(2) + "%"
        elif "Read 2 with adapter:" in line:
            m = re.search(r"([\d,]+)\s+\(([\d.]+)%\)", line)
            if m:
                current["R2_with_adapter"] = m.group(2) + "%"
        elif "Pairs that were too short:" in line:
            m = re.search(r"([\d,]+)\s+\(([\d.]+)%\)", line)
            if m:
                current["Too_short"] = m.group(2) + "%"
        elif "Pairs discarded as untrimmed:" in line:
            m = re.search(r"([\d,]+)\s+\(([\d.]+)%\)", line)
            if m:
                current["Discarded_untrimmed"] = m.group(2) + "%"
        elif "Pairs written (passing filters):" in line:
            m = re.search(r"([\d,]+)\s+\(([\d.]+)%\)", line)
            if m:
                current["Pairs_passing"] = m.group(2) + "%"
if current:
    samples.append(current)
headers = ["Sample", "R1_with_adapter", "R2_with_adapter", "Too_short", "Discarded_untrimmed", "Pairs_passing"]
print("\t".join(headers))
for s in samples:
    print("\t".join(s.get(h, "NA") for h in headers))
EOF
// !SECTION

// SECTION - building manifest file
# build manifest file and skip P38114_130,P38114_137,P38114_138,P38114_139,P38114_146 in the end, there will be 45 samples for the downstream analysis
# based on the metadata to generate the manifest file
# note the format of the manifest file, the 1st column is sample-id，2nd is R1，3rd is R2
awk 'BEGIN{OFS="\t"} 
NR==1{print "sample-id", "forward-absolute-filepath", "reverse-absolute-filepath"} 
NR>1 && $1!="P38114_130" && $1!="P38114_137" && $1!="P38114_138" && $1!="P38114_139" && $1!="P38114_146" {
    split($1, a, "_1")
    sample_num = a[2]
    print $1, \
        "/Users/wenxia.ren/Documents/16SrRNA/trimmed/"$1"_S"sample_num"_L001_R1_001_trimmed.fastq.gz", \
        "/Users/wenxia.ren/Documents/16SrRNA/trimmed/"$1"_S"sample_num"_L001_R2_001_trimmed.fastq.gz"
}' \
/Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt > \
/Users/wenxia.ren/Documents/16SrRNA/trimmed/manifest
// !SECTION

// SECTION -  QC of the trimmed fastq files
# QC again
tail -n +2 /Users/wenxia.ren/Documents/16SrRNA/trimmed/manifest | \
    while IFS=$'\t' read -r sample_id r1 r2; do
        echo "Processing: $sample_id" "$r1" "$r2"
        fastqc "$r1" "$r2" \
            -o /Users/wenxia.ren/Documents/16SrRNA/fastqc_trimmed \
            -t 8
    done
# merge together
multiqc /Users/wenxia.ren/Documents/16SrRNA/fastqc_trimmed -o /Users/wenxia.ren/Documents/16SrRNA/fastqc_trimmed
// !SECTION

// SECTION QIIME2 analysis -  ASV inferring and taxonomy annotation
// NOTE - QIIME2 - importing data quality filtering & Infer Amplicon Sequence Variants (ASVs) 
############### importing data, convert the  trimmed fastq into  QIIME2 format, .qza file
# PairedEndSequencesWithQuality means its fastq file
# PairedEndFastqManifest = assign path by manifest
# Phred33, quality
# V2: manifest format, 1st column is sample-id，2nd is R1，3rd is R2
# .qza is a zip file, QIIME2 Artifact, you can unzip it, it contains provenance, metadata
time qiime tools import \
    --type 'SampleData[PairedEndSequencesWithQuality]' \
    --input-format PairedEndFastqManifestPhred33V2  \
    --input-path /Users/wenxia.ren/Documents/16SrRNA/trimmed/manifest \
    --output-path /Users/wenxia.ren/Documents/16SrRNA/results/trimmed_reads.qza 
# time: 19:30.32 total
########################################################################################################################################################################################################################
// NOTE - Summarize demultiplexed sequences
# for the demultiplexed sequence data, to generate a visual summary of it. This allows you to determine how many sequences were obtained per sample, 
# and also to get a summary of the distribution of sequence qualities at each position in your sequence data, and provide info for "--p-trunc-len-f", "--p-trunc-len-r"
# ".qza", QIIME2 Visualization, can be open by using "qiime tools view "
time qiime demux summarize \
  --i-data /Users/wenxia.ren/Documents/16SrRNA/results/trimmed_reads.qza \
  --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/trimmed_reads.qzv
# time: 19:27.02 total
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/trimmed_reads.qzv
# trun >Q25
# R1+R2 >20bp overlap
# V3-V4 = 460bp，so trunc_f + trunc_r > 460 + 20 = 480bp
########################################################################################################################################################################################################################
// NOTE - DADA2 denoise，change reads into ASV
//ANCHOR key step 1
# DADA2 denoise，change reads into ASV. Based on the plots in demux.qzv, choose the values for --p-trunc-len and --p-trim-left in this case
# trim + merge paired-end reads + denoise
# -p-trim-left-f 17 / -p-trim-left-r 21, remove the primers（341F=17bp，805R=21bp), no this one, I have already removed the primers in the cutadapt step, so no need to trim again.
# p-trunc-len-f 270 / p-trunc-len-r 220, based on the demux results, overlap 270+220-464 = 26bp  > 16bp, so the overlap is enough for merging
# the original pool method is independent
"""
# it takes 1:58:02.03 total when --p-pooling-method pseudo \
# the data is saved as the feature-table2.qza
# there are more asv when using --p-pooling-method pseudo rather then the default independent, because the pseudo pooling method can use the information across samples to help identify rare ASVs, 
# while the independent method treats each sample separately, which may lead to the loss of rare ASVs that are present in low abundance in individual samples but are more abundant when considering all samples together.
# so the pseudo pooling method is more sensitive to rare ASVs, which can be important for understanding the full diversity of microbial communities.
"""
"""
Filtering - Dereplicate - Learning Error Rates - Denoise samples - Merge paired reads - Remove chimeras
"""
time qiime dada2 denoise-paired \
  --i-demultiplexed-seqs /Users/wenxia.ren/Documents/16SrRNA/results/trimmed_reads.qza \
  --p-trim-left-f 0 \
  --p-trim-left-r 0 \
  --p-trunc-len-f 270 \
  --p-trunc-len-r 220 \
  --p-chimera-method consensus \
  --p-n-threads 10 \
  --p-pooling-method pseudo \
  --o-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table.qza \
  --o-representative-sequences /Users/wenxia.ren/Documents/16SrRNA/results/rep-seqs.qza \
  --o-denoising-stats /Users/wenxia.ren/Documents/16SrRNA/results/denoising-stats.qza \
  --o-base-transition-stats /Users/wenxia.ren/Documents/16SrRNA/results/base-transition-stats.qza \
  --verbose 2>&1 | tee /Users/wenxia.ren/Documents/16SrRNA/results/dada2_log.txt
# 2) Filtering
# 3) Learning Error Rates
# 564660450 total bases in 2091335 reads from 1 samples will be used for learning the error rates.
# 460093700 total bases in 2091335 reads from 1 samples will be used for learning the error rates.
# 4) Denoise samples .............................................
#    Pseudo-pool step .............................................
# 5) Remove chimeras (method = consensus)
# 6) Report read numbers through the pipeline
# 7) Write output
# time: 2:12:47.60 total

# check the length distribution of rep-seqs
time qiime feature-table tabulate-seqs \
  --i-data /Users/wenxia.ren/Documents/16SrRNA/results/rep-seqs.qza \
  --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/rep-seqs.qzv
# 1:08.47 total
# mapping the ASV into NCBI BLAST to compare if its 16S rRNA
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/rep-seqs.qzv

// NOTE you can see here that the non-chimeric among all the samples are the same.
qiime metadata tabulate \
  --m-input-file /Users/wenxia.ren/Documents/16SrRNA/results/denoising-stats.qza \
  --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/denoising-stats.qzv
# based on the non-chimeric, I decided to rm the P38114_138, P38114_139, 137 samples, too low here. 
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/denoising-stats.qzv
//!SECTION
########################################################################################################################################################################################################################

//SECTION  - SSURef database and classifer training
// NOTE -  SSURef database downloading
# https://github.com/tripitakit/qiime2classifiers.git
# Two elements are required for training the classifier: the reference sequences and the corresponding taxonomic classifications
########################################################################################################################################################################################################################
# another way to downlaod, downloading the taxonomy data and representative sequence from silva 138 database
# SSURef = redundant small subunit reference.
# LSURef = redundant large subunit reference. 
# SSURef_NR99 = non-redundant (clustered at 99% similarity) small subunit reference.
########################################################################################################################################################################################################################
"""
SILVA NR99, sequences for bacteria：
~100% resolution: phylum/class/order/family 
~85% resolution with genus annotation
~50-60% resolution with species annotation
"""
// NOTE - self-training the classifier and evaluate the classifier
"""
SILVA 138.2 SSU NR99 341F-805R Classifier
Database: SILVA 138.2 SSU NR99
Target Region: 341F-805R (V3-V4)
QIIME2 Version: 2026.01
Training Method: RESCRIPt pipeline with Naive Bayes classifier
Primer Sequences:
Forward (341F): CCTACGGGNGGCWGCAG
Reverse (805R): GACTACHVGGGTATCTAATCC
"""
# Download SILVA Database, the newest version is 138.2, which was released in 2024-05-28, and it is the latest version of the SILVA database as of June 2024.
time qiime rescript get-silva-data \
    --p-version '138.2' \
    --p-target 'SSURef_NR99' \
    --o-silva-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs.qza \
    --o-silva-taxonomy /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-tax.qza
# SSURef database preprocessing
# Convert RNA to DNA Sequences
time qiime rescript reverse-transcribe \
    --i-rna-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs.qza \
    --o-dna-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-dna.qza
# “Culling” low-quality sequences with cull-seqs
# Here we’ll remove sequences that contain 5 or more ambiguous bases (IUPAC compliant ambiguity bases) and any homopolymers that are 8 or more bases in length.
# filtering sequences by length and taxonomy
time qiime rescript cull-seqs \
    --i-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-dna.qza\
    --o-clean-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-cleaned.qza \
    --p-n-jobs 12
# Filter Sequences by Length and Taxonomy
time qiime rescript filter-seqs-length-by-taxon \
    --i-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-cleaned.qza \
    --i-taxonomy /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-tax.qza \
    --p-labels Archaea Bacteria Eukaryota \
    --p-min-lens 900 1200 1400 \
    --o-filtered-seqs /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-filt.qza \
    --o-discarded-seqs /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-discard.qza
# time: 40 mins
# 1200bp for bacterial，900 for Archaea
# Dereplicate Sequences, using the "uniq" mode and disabling rank handles
time qiime rescript dereplicate \
    --i-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-filt.qza \
    --i-taxa /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-tax.qza \
    --p-mode 'uniq' \
    --p-rank-handles 'disable' \
    --o-dereplicated-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-derep-uniq.qza \
    --o-dereplicated-taxa /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-tax-derep-uniq.qza \
    --p-threads 12
# 2:48.20 total

// NOTE extract the classifier region from the full-length 16S rRNA gene sequences
#  extract V3-V4 region from the full-length 16S rRNA gene sequences
time qiime feature-classifier extract-reads \
    --i-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-derep-uniq.qza \
    --p-f-primer CCTACGGGNGGCWGCAG \
    --p-r-primer GACTACHVGGGTATCTAATCC \
    --p-n-jobs 10 \
    --o-reads /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-v3-v4-ref-seqs.qza
# time: 3:08.05 total
time qiime rescript dereplicate \
    --i-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-v3-v4-ref-seqs.qza \
    --i-taxa /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-tax-derep-uniq.qza \
    --o-dereplicated-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-341f-806r-uniq.qza \
    --o-dereplicated-taxa /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-tax-341f-806r-derep-uniq.qza \
    --p-threads 12
# train the classifier and evaluate the classifier
time qiime rescript evaluate-fit-classifier \
    --i-sequences /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-seqs-341f-806r-uniq.qza \
    --i-taxonomy /Users/wenxia.ren/Documents/16SrRNA/classifiers/silva-138_2-ssu-nr99-tax-341f-806r-derep-uniq.qza \
    --o-classifier /Users/wenxia.ren/Documents/16SrRNA/classifiers/classifier_silva-138_2-ssu-nr99-v3-v4.qza  \
    --o-observed-taxonomy /Users/wenxia.ren/Documents/16SrRNA/classifiers/classifier_silva-138_2-ssu-nr99-v3-v4-predicted-taxonomy.qza \
    --o-evaluation /Users/wenxia.ren/Documents/16SrRNA/classifiers/classifier_silva-138_2-ssu-nr99-v3-v4-fit-classifier-evaluation.qzv \
    --p-n-jobs 12
# 5:59.90 total
"""
Creation Details
Source Database:      SILVA (https://www.arb-silva.de/)
SILVA Version:        138.2
QIIME2 Version:       q2cli version 2025.7.0
Parameters:
Region:               V3-V4 341F-805R
Primer Set:           341F: CCTACGGGNGGCWGCAG
                      805R: GACTACHVGGGTATCTAATCC
Taxonomic Ranks:      7-ranks (no species)
Dereplication Mode:   uniq
"""
"""
Based on this new version of the classifier, the percentage of ASV only annotated at the bacterial_ level with phylum decrease a a lot.
"""
//!SECTION

//SECTION taxonomy annotation
# based on the non-chimeric, I decided to rm the P38114_138, P38114_139, 137 samples
# qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/denoising-stats.qzv
# rm the P38114_137,P38114_138,P38114_139, the non-chimera is too low
# ========== annotation ==========
time qiime feature-classifier classify-sklearn \
    --i-classifier /Users/wenxia.ren/Documents/16SrRNA/classifiers/classifier_silva-138_2-ssu-nr99-v3-v4.qza \
    --i-reads /Users/wenxia.ren/Documents/16SrRNA/results/rep-seqs.qza \
    --p-n-jobs 12 \
    --o-classification /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qza \
    --verbose
# taxonomy.qza 0.7 is the default
# time: 3:10.28 total
# ========== check the classification result ==========
time qiime metadata tabulate \
    --m-input-file /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qza \
    --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qzv
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qzv
//!SECTION

//SECTION export the taxonomy 
qiime tools export \
  --input-path /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qza \
  --output-path /Users/wenxia.ren/Documents/16SrRNA/results/exported/taxonomy
# /Users/wenxia.ren/Documents/16SrRNA/results/exported/taxonomy.tsv
//!SECTION

//SECTION filter mitochondria, chloroplast, unassigned 
"""
why remove mitochondria,chloroplast,unassigned 16S was used to amplify bacteria, but mitochondria (from huamn),chloroplast are from ancient bacteria, if not, it will raise false positive. some asv only goes here d__Bacteria, not reliable, delete later 
"""
# there are "Unassigned", "d__Eukaryota", -p-include is OR relation 
# there is still "unassigned" in the taxomony, so I will add "unassigned" into the --p-exclude
# if add "--p-include p__ ", the unmber of unique ASV will decrease from 6000+ to 2000+
time qiime taxa filter-table \
    --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table.qza \
    --i-taxonomy /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qza \
    --p-exclude mitochondria,chloroplast,unassigned \
    --p-include d__Bacteria \
    --o-filtered-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered2.qza 
"""
keep the ASV with taxonomy annotation at least at the domain level, which is more reliable than those only annotated at kingdom level,
keep the ASV with taxonomy annotation at least at the phylum level
"""
"""
time qiime taxa filter-table \
    --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered.qza \
    --i-taxonomy /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qza \
    --p-include p__ \
    --o-filtered-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered2.qza
"""
//!SECTION

//SECTION filter low-abundance ASV
############################################################################################################################################################################################################################################
//TODO - asv filtering
# total-frequency-based filtering and contingency-based filtering 
# total-frequency-based filtering: remove features with low total abundance across all samples, which are likely to be spurious or sequencing errors.
# this will remove the singletons
# this filter remove all features with a total abundance(summed across all samples) of less than 2 as follows
# i have tested when those parameters are set to 3/3, the unique ASV will decrease from 6000+ to 4202, the total will decrease by 2 millions
time qiime feature-table filter-features \
  --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered2.qza \
  --p-min-frequency 2 \
  --p-min-samples 2 \
  --o-filtered-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre.qza
//!SECTION

//SECTION taxa barplot based on the feature table
time qiime taxa barplot \
    --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre.qza \
    --i-taxonomy /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qza \
    --m-metadata-file /Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt \
    --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/taxa-barplot.qzv
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/taxa-barplot.qzv

# exported the final feature table
qiime tools export \
  --input-path /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre.qza \
  --output-path /Users/wenxia.ren/Documents/16SrRNA/results/exported/feature-table
//!SECTION

//SECTION EXTRA TEST
qiime taxa collapse \
  --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre.qza \
  --i-taxonomy /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qza \
  --p-level 6 \
  --o-collapsed-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre-collapsed.qza
qiime feature-table summarize \
    --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre-collapsed.qza \
    --o-feature-frequencies /Users/wenxia.ren/Documents/16SrRNA/results/feature-frequencies-filtered-collapsed.qza \
    --o-sample-frequencies /Users/wenxia.ren/Documents/16SrRNA/results/sample-frequencies-filtered-collapsed.qza \
    --o-summary /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-summary-filtered-collapsed.qzv
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-summary-filtered-collapsed.qzv
# you can see the percentage of "d__Bacteria;__;__;__;__;__" is lower
//!SECTION

//SECTION filter sequences based on the new asv table
# contingency-based filtering
# Features that are present in only eight(>10%) samples could be filtered from a feature table as follows
# ========== check filtered table ==========
time qiime feature-table summarize \
    --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre.qza \
    --o-feature-frequencies /Users/wenxia.ren/Documents/16SrRNA/results/feature-frequencies-filtered.qza \
    --o-sample-frequencies /Users/wenxia.ren/Documents/16SrRNA/results/sample-frequencies-filtered.qza \
    --o-summary /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-summary-filtered.qzv
# the general overview of the ASV: the reads for each sample. the total number of the ASV
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-summary-filtered.qzv
# 2,741 unique asv, 266229
# mean frequency: 262,329,   400,120。 266,229
# maximum frequency: 3,060,413.  3,074,168
# the unique features decreased from 22256 to 6977
time qiime feature-table filter-seqs \
  --i-data /Users/wenxia.ren/Documents/16SrRNA/results/rep-seqs.qza \
  --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre.qza \
  --o-filtered-data /Users/wenxia.ren/Documents/16SrRNA/results/seqs-filtered.qza
# "/seqs-filtered.qza" will be used for the downstream analysis, such as phylogenetic tree construction, taxonomy annotation, etc.
//!SECTION

//SECTION check the length distribution of the filtered rep-seqs
time qiime feature-table tabulate-seqs \
  --i-data /Users/wenxia.ren/Documents/16SrRNA/results/seqs-filtered.qza \
  --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/seqs-filtered.qzv
# 1:08.47 total
# mapping the ASV into NCBI BLAST to compare if its 16S rRNA
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/seqs-filtered.qzv
# here, you can see the strength of the filtered seq lenght fits with the expectation.
# Mean Length is 401.91, 9% 401
//!SECTION

############################################################################################################################################################################################################################################
// NOTE - rarefaction depth selection for Alpha and beta diversity analysis
"""
//TODO - SRS to subsample all the reads
qiime srs SRS \
  --i-table  /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered2.qza \
  --p-c-min 421033 \
  --o-normalized-table  /Users/wenxia.ren/Documents/16SrRNA/results/normal.qza \
  --verbose
"""
# you can upload this file "/Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered2.qza" into the SRS Shiny App, u can see the change, it takes too long using the scripts
//SECTION rarefaction depth selection for Alpha and beta diversity analysis
# chooose the minimum sequence length for rarefaction depth: 3,060,653
# alpha rarefaction， set as --p-max-depth the number of sequences of the biggest sample, 
# so you can see full curves in the plot. samples with less depth are not removed from the rarefaction plot
# 3,060,653
time qiime diversity alpha-rarefaction \
    --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre.qza \
    --i-phylogeny /Users/wenxia.ren/Documents/16SrRNA/results/rooted-tree.qza \
    --p-max-depth 3060653 \
    --p-steps 20 \
    --p-metrics chao1 \
    --p-metrics enspie \
    --p-metrics faith_pd \
    --p-metrics observed_features \
    --p-metrics shannon \
    --m-metadata-file /Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt \
    --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/alpha-rarefaction-3.qzv
# there will be 20 steps/points among 0-3,060,653
# normally the 3,060,653 is enough for the alpha and beta diversity analysis, because the curve for observed features and shannon already reach the plateau, but I will choose 3,060,653, which is the minimum sequence number among all the samples, so that I can include all the samples in the downstream analysis.
# time:  15:26.25 total
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/alpha-rarefaction-2.qzv
# based on the results, we will choose the minimun depth, 262329

//!SECTION
//SECTION - phylogenetic tree construction
# 1） de novo phylogenetic tree creation
#  align ASV
time qiime alignment mafft \
  --i-sequences /Users/wenxia.ren/Documents/16SrRNA/results/seqs-filtered.qza \
  --o-alignment /Users/wenxia.ren/Documents/16SrRNA/results/aligned-rep-seqs.qza \
  --p-n-threads 13
# time:1:05.64 total
# mask the alignment to remove highly variable positions that may not be phylogenetically informative
# this one takes time !!!
time qiime alignment mask \
  --i-alignment /Users/wenxia.ren/Documents/16SrRNA/results/aligned-rep-seqs.qza \
  --o-masked-alignment /Users/wenxia.ren/Documents/16SrRNA/results/masked-aligned-rep-seqs.qza
# time: 3:05.36 total
# the masked alignment is used to build the phylogenetic tree, which is faster and more accurate than using the unmasked alignment
# build tree
# unrooted tree
time qiime phylogeny fasttree \
  --i-alignment /Users/wenxia.ren/Documents/16SrRNA/results/masked-aligned-rep-seqs.qza \
  --o-tree /Users/wenxia.ren/Documents/16SrRNA/results/unrooted-tree.qza \
  --p-n-threads 13
# time: 4:35.59 total     
# rooted tree
time qiime phylogeny midpoint-root \
  --i-tree /Users/wenxia.ren/Documents/16SrRNA/results/unrooted-tree.qza \
  --o-rooted-tree /Users/wenxia.ren/Documents/16SrRNA/results/rooted-tree.qza
# Phylogenetic tree done!

//!SECTION
//SECTION - export the phylogenetic tree
# export newick format
qiime tools export \
  --input-path /Users/wenxia.ren/Documents/16SrRNA/results/rooted-tree.qza \
  --output-path /Users/wenxia.ren/Documents/16SrRNA/results/rooted-tree-exported
qiime tools export \
  --input-path /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qza \
  --output-path /Users/wenxia.ren/Documents/16SrRNA/results/taxonomy-exported

python3 -c "
from skbio import TreeNode
tree = TreeNode.read('/Users/wenxia.ren/Documents/16SrRNA/results/rooted-tree-exported/tree.nwk')
tips = list(tree.tips())
print(f'the number of the nodes: {len(tips)}')
print(f'if there is a root: {tree.is_root()}')
neg = [n for n in tree.traverse() if n.length and n.length < 0]
print(f'negative branch length count: {len(neg)}')
"
# remove the features (ASV) in the table not in the phylogey tree
"""
or you can set the four steps above as one command line below. its is doing the same stuff
time qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences /Users/wenxia.ren/Documents/16SrRNA/results/seqs-filtered.qza \
  --o-alignment /Users/wenxia.ren/Documents/16SrRNA/results/aligned-rep-seqs.qza \
  --o-masked-alignment /Users/wenxia.ren/Documents/16SrRNA/results/masked-aligned-rep-seqs.qza \
  --o-tree /Users/wenxia.ren/Documents/16SrRNA/results/unrooted-tree.qza \
  --o-rooted-tree /Users/wenxia.ren/Documents/16SrRNA/results/rooted-tree.qza \
  --p-n-threads 13
"""

//!SECTION
//SECTION - diversity analysis
#############################################################################################################################################  
# Alpha and beta diversity analysis
# Core Metrics that QIIME 2 calculated
# if you already have the diversity file, remember to remove it before you try again !!
# set the sampling-depth as 421033, 1) to include all the sample, 2) the shannon already reach the plaeuto
rm -rf /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results
time qiime diversity core-metrics-phylogenetic \
  --i-phylogeny /Users/wenxia.ren/Documents/16SrRNA/results/rooted-tree.qza \
  --i-table /Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre.qza \
  --p-sampling-depth 266229 \
  --m-metadata-file /Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt \
  --output-dir /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results \
  --p-n-jobs-or-threads 13

# other metrics, such as chao1, ace, simpson, inverse_simpson(enspie), can be calculated by using the command below
for metric in chao1 ace simpson enspie; do
    qiime diversity alpha \
        --i-table /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results/rarefied_table.qza \
        --p-metric $metric \
        --o-alpha-diversity /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results/${metric}_vector.qza
done
# time:  2:36.12
//!SECTION

//SECTION - export the alpha diversity results
# Alpha diversity (within samples)
# We will now test for associations between categories in the sample metadata file and alpha diversity data
# Faith's Phylogenetic Diversity
# faith_pd
for metric in faith_pd shannon evenness observed_features chao1; do
    echo $metric ;
    qiime diversity alpha-group-significance \
        --i-alpha-diversity /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results/${metric}_vector.qza \
        --m-metadata-file /Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt \
        --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/${metric}-significance.qzv
done

//NOTE export the alpha diversity metrics for Python plotting
# export alpha diversity metrics for Python plotting
mkdir -p "$results/exported/alpha_diversity"
for metric in faith_pd shannon evenness observed_features chao1; do
    qiime tools export \
        --input-path "$results/core-metrics-results/${metric}_vector.qza" \
        --output-path "$results/exported/alpha_diversity/${metric}"
done
# output：alpha-diversity.tsv，two columns：sample-id and the metric value
# the output file: /Users/wenxia.ren/Documents/16SrRNA/results/exported/alpha_diversity/alpha_diversity_combined.tsv
# merge the four alpha diversity metrics into one file for easier plotting in Python/R
python3 << 'EOF'
import pandas as pd
import os
base = "/Users/wenxia.ren/Documents/16SrRNA/results/exported/alpha_diversity"
metrics = ["faith_pd", "shannon", "evenness", "observed_features", "chao1"]
dfs = []
for m in metrics:
    path = os.path.join(base, m, "alpha-diversity.tsv")
    df = pd.read_csv(path, sep="\t", index_col=0)
    df.columns = [m]
    dfs.append(df)
combined = pd.concat(dfs, axis=1)
combined.index.name = "sample-id"
combined.to_csv(os.path.join(base, "alpha_diversity_combined.tsv"), sep="\t")
print(f"Combined alpha diversity: {combined.shape}")
print(combined.head())
EOF

//!SECTION
//SECTION export beta diversity results 
# loop for the beta-group-significance, PERMANOVA, differences among group
Group=("region" "status" "group")
for category in "${Group[@]}"; do
    echo $category ;
    for metric in unweighted_unifrac weighted_unifrac bray_curtis jaccard; do
        qiime diversity beta-group-significance \
            --i-distance-matrix /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results/${metric}_distance_matrix.qza \
            --m-metadata-file /Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt \
            --m-metadata-column "$category" \
            --p-method permdisp \
            --p-pairwise \
            --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/${category}-${metric}-permdisp.qzv
    done
done
# complementary “status+region”，can delete later
qiime diversity adonis \
    --i-distance-matrix /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results/weighted_unifrac_distance_matrix.qza \
    --m-metadata-file /Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt \
    --p-formula "status+region" \
    --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/adonis-weighted-unifrac.qzv
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/adonis-weighted-unifrac.qzv
# beta diversity for alpha
for metric in chao1 ace simpson enspie; do
    qiime diversity alpha-group-significance \
        --i-alpha-diversity /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results/${metric}_vector.qza \
        --m-metadata-file /Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt \
        --o-visualization /Users/wenxia.ren/Documents/16SrRNA/results/${metric}-group-significance.qzv
done
//!SECTION

//SECTION - export the feature table and taxonomy for downstream analysis
# Exporting a feature table and convert qiime format into a normal format
cd /Users/wenxia.ren/Documents/16SrRNA/results/
# rep-seqs-46samples.qza, ASV sequencing, will be change into fasta format
# feature-table-46samples.qza, feature table（OTU/ASV）, will be changed into BIOM format
# taxonomy.qza: annotation, will be changed into tsv file
for f in seqs-filtered.qza feature-table-filtered-fre.qza taxonomy.qza ; do 
echo $f; qiime tools export --input-path $f --output-path exported; done
# merge taxonomy into BIOM 
biom add-metadata \
-i exported/feature-table.biom \
-o exported/feature-table.taxonomy.biom \
--observation-metadata-fp exported/taxonomy.tsv \
--observation-header OTUID,taxonomy,confidence
# convert BIOM into TSV
biom convert \
-i exported/feature-table.taxonomy.biom \
-o exported/feature-table.taxonomy.txt \
--to-tsv --header-key taxonomy

//SECTION - ANCOM-BC analysis
basepath="/Users/wenxia.ren/Documents/16SrRNA"
results="$basepath/results"
metadata="$basepath/rawdata/metadata.txt"
//NOTE separate feature table into different taxonomic levels
# level 6 = genus, level 5 = family, level 2 = phylum
for level in 2 5 6; do
    echo "Collapsing to level $level..."
    qiime taxa collapse \
        --i-table "/Users/wenxia.ren/Documents/16SrRNA/results/feature-table-filtered-fre.qza" \
        --i-taxonomy "/Users/wenxia.ren/Documents/16SrRNA/results/taxonomy.qza" \
        --p-level $level \
        --o-collapsed-table "/Users/wenxia.ren/Documents/16SrRNA/results/table-l${level}.qza"
done
# level 2 = phylum, level 5 = family, level 6 = genus
# 1.2 ANCOM-BC — status (HC vs LC) 
//NOTE ANCOM-BC within different status (HC vs LC)
# The data below are based on the  genus level 
# single fixed effect (status or region)
Group=("status" "group" "status+region")
Group=("status+region")
for level in 2 5 6; do
    echo "ANCOM-BC for level $level with group as formula..."
    for category in "${Group[@]}"; do
        echo $category
        safe_name="${category//+/_}"
        qiime composition ancombc \
            --i-table "/Users/wenxia.ren/Documents/16SrRNA/results/table-l${level}.qza" \
            --m-metadata-file "/Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt" \
            --p-formula "$category" \
            --o-differentials "/Users/wenxia.ren/Documents/16SrRNA/results/ancombc-l${level}-${safe_name}.qza" \
            --verbose
        # convert the ANCOM-BC output to a format that can be visualized by the da-barplot plugin
        qiime composition da-barplot \
            --i-data "/Users/wenxia.ren/Documents/16SrRNA/results/ancombc-l${level}-${safe_name}.qza" \
            --p-significance-threshold 0.05 \
            --p-level-delimiter ";" \
            --o-visualization "/Users/wenxia.ren/Documents/16SrRNA/results/ancombc-l${level}-${safe_name}-table.qzv"   
        # export the results for better visualization in Python/R
        qiime tools export \
            --input-path "/Users/wenxia.ren/Documents/16SrRNA/results/ancombc-l${level}-${safe_name}.qza" \
            --output-path "/Users/wenxia.ren/Documents/16SrRNA/results/exported/ancombc-l${level}-${safe_name}"     
    done
done
qiime tools view /Users/wenxia.ren/Documents/16SrRNA/results/ancombc-l6-status-table.qzv
# lfc: Log Fold Change, the change in abundance between two groups, positive = higher in Long COVID, negative = higher in HC
# se: Standard Error, reflects the uncertainty of the estimate, smaller is more precise
# W: Wald statistic, a test statistic used to assess the significance of the estimated coefficients in the model
# p: P-value
# q: Q-value, the p-value after multiple testing correction (FDR correction), this is the key to determine significance
# diff: Differential, a boolean value indicating whether the feature is significantly different between groups (TRUE) or not (FALSE)
# passed_ss: passed Sensitivity Analysis, specific to ANCOM-BC2, TRUE = results are robust and reliable, FALSE = results are sensitive to parameters and should be interpreted with caution
# the output contains: differentials.tsv, lfc / se / W / p_val / q_val
"""
for the ANCOM-BC output regarding "status":
on level 2, there is no significant difference between HC and LC
on level 5, there are families significantly different between HC and LC
on level 6, there are genera significantly different
"""
//NOTE ANCOM-BC for the specific region (cecum, ileum, sigmoid) within different status (HC vs LC)
# The data below are based on the  genus level
basepath="/Users/wenxia.ren/Documents/16SrRNA"
results="$basepath/results"
metadata="$basepath/rawdata/metadata.txt"
declare -A regions=(
    ["cecum"]="HC-C LC-C"
    ["ileum"]="HC-I LC-I"
    ["sigmoid"]="HC-S LC-S"
)

for level in 6; do
    echo "ANCOM-BC for level $level with group as formula..."
    for region in cecum ileum sigmoid; do
        groups="${regions[$region]}"
        g1=$(echo $groups | cut -d' ' -f1)
        g2=$(echo $groups | cut -d' ' -f2)
        echo "Processing $region: $g1 vs $g2..."
        # filter the feature table for the specific region
        qiime feature-table filter-samples \
            --i-table "$results/table-l${level}.qza" \
            --m-metadata-file "$metadata" \
            --p-where "[group] IN ('${g1}', '${g2}')" \
            --o-filtered-table "$results/table-l${level}-${region}.qza"
        # run ANCOM-BC for the filtered table
        qiime composition ancombc \
            --i-table "$results/table-l${level}-${region}.qza" \
            --m-metadata-file "$metadata" \
            --p-formula "status" \
            --o-differentials "$results/ancombc-l${level}-${region}.qza" \
            --verbose
        qiime composition da-barplot \
            --i-data "$results/ancombc-l${level}-${region}.qza" \
            --p-significance-threshold 0.05 \
            --p-level-delimiter ";" \
            --o-visualization "$results/ancombc-l${level}-${region}.qzv"
        # export
        qiime tools export \
            --input-path "$results/ancombc-l${level}-${region}.qza" \
            --output-path "$results/exported/ancombc-l${level}-${region}/"
    done
done

//SECTION exporting relative abundance for downstream analysis
mkdir -p "/Users/wenxia.ren/Documents/16SrRNA/results/exported/relative_abundance"
for level in 1 2 3 4 5 6; do
    echo "Exporting relative abundance at level $level..."
    # change to relative abundance
    qiime feature-table relative-frequency \
        --i-table "/Users/wenxia.ren/Documents/16SrRNA/results/table-l${level}.qza" \
        --o-relative-frequency-table "/Users/wenxia.ren/Documents/16SrRNA/results/table-l${level}-relative.qza"
    # convert biom → tsv
    qiime tools export \
        --input-path "/Users/wenxia.ren/Documents/16SrRNA/results/table-l${level}-relative.qza" \
        --output-path "/Users/wenxia.ren/Documents/16SrRNA/results/exported/relative_abundance/l${level}"
    biom convert \
        -i "/Users/wenxia.ren/Documents/16SrRNA/results/exported/relative_abundance/l${level}/feature-table.biom" \
        -o "/Users/wenxia.ren/Documents/16SrRNA/results/exported/relative_abundance/l${level}/feature-table.tsv" \
        --to-tsv
done
# output：feature-table.tsv，row is taxa，column is samples，value is relative abundance (0-1)
# barplot, supplement rarefied table version
time qiime taxa barplot \
    --i-table "$results/core-metrics-results/rarefied_table.qza" \
    --i-taxonomy "$results/taxonomy.qza" \
    --m-metadata-file "$metadata" \
    --o-visualization "$results/taxa-barplot-rarefied.qzv"
qiime tools view "$results/taxa-barplot-rarefied.qzv"

//!SECTION
//SECTION export for potting in R or python
# export feature table, taxonomy and rooted tree for downstream analysis in R or Python
mkdir -p "/Users/wenxia.ren/Documents/16SrRNA/results/exported-for-r"
for f in feature-table-filtered-fre.qza taxonomy.qza rooted-tree.qza; do
    echo "Exporting $f..."
    qiime tools export \
        --input-path "/Users/wenxia.ren/Documents/16SrRNA/results/$f" \
        --output-path "/Users/wenxia.ren/Documents/16SrRNA/results/exported-for-r"
done
# convert biom → tsv for feature table
biom convert \
  -i /Users/wenxia.ren/Documents/16SrRNA/results/exported-for-r/feature-table.biom \
  -o /Users/wenxia.ren/Documents/16SrRNA/results/exported-for-r/feature-table.tsv \
  --to-tsv

for metric in evenness_vector shannon_vector observed_features_vector weighted_unifrac_distance_matrix; do
  qiime tools export \
    --input-path /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results/${metric}.qza \
    --output-path /Users/wenxia.ren/Documents/16SrRNA/results/core-metrics-results/${metric}
done

qiime tools export \
  --input-path /Users/wenxia.ren/Documents/16SrRNA/results/ancombc-l6-group.qza \
  --output-path /Users/wenxia.ren/Documents/16SrRNA/results/ancombc-l6-sigmoid
# export l6 collapsed table
qiime tools export \
  --input-path /Users/wenxia.ren/Documents/16SrRNA/results/table-l6.qza \
  --output-path /Users/wenxia.ren/Documents/16SrRNA/results/exported/table-l6
# change to tsv
biom convert \
  -i /Users/wenxia.ren/Documents/16SrRNA/results/exported/table-l6/feature-table.biom \
  -o /Users/wenxia.ren/Documents/16SrRNA/results/exported/table-l6/feature-table-l6.tsv \
  --to-tsv

head -3 /Users/wenxia.ren/Documents/16SrRNA/results/exported/table-l6/feature-table-l6.tsv

biom convert \
  -i /Users/wenxia.ren/Documents/16SrRNA/results/exported/feature-table/feature-table.biom \
  -o /Users/wenxia.ren/Documents/16SrRNA/results/exported/feature-table/feature-table.tsv \
  --to-tsv  
# Compositional normalization: With this method we normalize the data to remove the compositional biases. 
# Here just two different methods will be covered: Total sum scaling (TSS),Centered log-ratio transformation (CLR)
# Beta diversity（UniFrac、Bray-Curtis）： CLR + Aitchison distance 
results="/Users/wenxia.ren/Documents/16SrRNA/results"
metadata="/Users/wenxia.ren/Documents/16SrRNA/rawdata/metadata.txt"
qiime gemelli rpca \
    --i-table "$results/feature-table-filtered-fre.qza" \
    --o-biplot "$results/aitchison-biplot.qza" \
    --o-distance-matrix "$results/aitchison-distance-matrix.qza"