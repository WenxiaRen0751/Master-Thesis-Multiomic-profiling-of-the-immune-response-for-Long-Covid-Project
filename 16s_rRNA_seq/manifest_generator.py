"""
manifest_generator.py

Purpose:
Generate two QIIME2-style manifest TSV files (sample-id, forward-absolute-filepath, reverse-absolute-filepath) for paired-end 16S rRNA amplicon sequencing data:

1. Raw data manifest
   - Scans `fastq_data/P38114_*` sample directories.
   - Locates paired R1/R2 FASTQ files under each sample's `02-FASTQ/` subfolder (searched recursively, since files may sit in nested run-batch folders).
   - Writes `fq-manifest-all.tsv` listing sample-id and absolute paths to the forward (R1) and reverse (R2) reads.
   - Samples missing either R1 or R2 are skipped and recorded in `missing`.

2. Trimmed data manifest
   - Scans the flat `trimmed/` directory for `*_R1_001_trimmed.fastq.gz` files (output of cutadapt primer trimming).
   - Derives the matching R2 filename and the sample-id by stripping the `_L001_R1_001_trimmed.fastq.gz` suffix and any trailing `_S##` well/lane index (e.g. Illumina sample sheet numbering).
   - Writes `fq-manifest-trimmed_all.tsv` in the same three-column format.
   - Samples with a missing R2 mate are skipped and recorded in `missing`.

Inputs
- base_path: directory containing per-sample raw FASTQ folders (`/Users/wenxia.ren/Documents/16SrRNA/rawdata/fastq_data`)
- trimmed_data_path: directory containing cutadapt-trimmed FASTQ files (`/Users/wenxia.ren/Documents/16SrRNA/trimmed`)

Outputs
- fq-manifest-all.tsv
- fq-manifest-trimmed_all.tsv

"""
# import necessary modules
import os
import glob
import re
# setting the base path for raw data and the output manifest file path
base_path = "/Users/wenxia.ren/Documents/16SrRNA/rawdata/fastq_data"
manifest_path = os.path.join(base_path, "fq-manifest-all.tsv")
with open(manifest_path, "w") as f:
    f.write("sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n")
    samples = sorted(glob.glob(os.path.join(base_path, "P38114_*")))
    count = 0
    missing = []
    
    for sample_dir in samples:
        sample_id = os.path.basename(sample_dir)
        
        r1_files = glob.glob(os.path.join(sample_dir, "02-FASTQ", "**", "*_R1_001.fastq.gz"), recursive=True)
        r2_files = glob.glob(os.path.join(sample_dir, "02-FASTQ", "**", "*_R2_001.fastq.gz"), recursive=True)
        
        if r1_files and r2_files:
            r1 = r1_files[0]
            r2 = r2_files[0]
            f.write(f"{sample_id}\t{r1}\t{r2}\n")
            count += 1
        else:
            missing.append(sample_id)

# manifest file generator for trimmed data
trimmed_data_path = "/Users/wenxia.ren/Documents/16SrRNA/trimmed"
manifest_trimmed_path = os.path.join(trimmed_data_path, "fq-manifest-trimmed_all.tsv")
with open(manifest_trimmed_path, "w") as f:
    f.write("sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n")
    count = 1
    missing = []
    # loop the path for forward file path
    r1_files = sorted(glob.glob(os.path.join(trimmed_data_path, "*_R1_001_trimmed.fastq.gz")))
    for r1 in r1_files:
        # the reverse file path
        r2 = r1.replace("_R1_001_trimmed.fastq.gz", "_R2_001_trimmed.fastq.gz")
        basename = os.path.basename(r1)
        sample_id_0 = basename.replace("_L001_R1_001_trimmed.fastq.gz", "")
        sample_id = re.sub(r'_S\d{2}$', '',sample_id_0 )

        if os.path.exists(r2):
            f.write(f"{sample_id}\t{r1}\t{r2}\n")
            count += 1
        else:
            missing.append(sample_id)


 
