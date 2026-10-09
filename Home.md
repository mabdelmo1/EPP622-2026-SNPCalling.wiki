# Lab Notebook Wiki — Template

**Instructions:** Copy each the template to your own github wiki. You are welcome to break into multiple pages if that makes it easier for you, just keep all the sections.

**Every command must be copy-pasteable and complete.** Not `ran fastp on the samples`. The actual command, with the actual arguments, in a formatted code block.

**Each command needs a comment.** What are you running and why? No need to be too long, but something like "Running FastQC to check the quality of the reads."

Your Name: Mai Abdelmotaleb

Server: UTK ISAAC cluster

Repository URL: https://github.com/mabdelmo1/EPP622-2026-SNPCalling.git

## Setup

Create directory and symbolically link provided files.

I created a separate Test 2 working directory and subdirectories for the raw reads, reference genome, evaluation files, and analysis outputs.

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo
mkdir -p test2
cd test2
mkdir -p raw_data ref check analyses
```

I created symbolic links to the provided FASTQ files so that I could use the original sequencing data without copying or modifying the instructor-provided files.

```bash
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*.fastq.gz raw_data/
```

I created symbolic links to the provided reference genome and its index files, which will be needed later for alignment and variant calling.

```bash
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/* ref/
```

I created symbolic links to the provided SNP truth set and evaluation script, which will later be used to compare my SNP calls with the known simulated variants.

```bash
ln -s /lustre/isaac24/proj/UTK0505/test2/check/* check/
```


## Step 1: Quality Control (FastQC + MultiQC)

### Commands

I created a directory for the initial FastQC analysis and moved into that directory.

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2
mkdir -p analyses/01_fastqc
cd analyses/01_fastqc
```

I activated the `snps` Conda environment containing the bioinformatics software used for this analysis.

```bash
conda activate snps
```

I checked that FastQC and MultiQC were available in the active Conda environment.

```bash
which fastqc
which multiqc
```

I ran FastQC on all eight raw paired-end FASTQ files to assess read quality, adapter contamination, sequence quality, and other possible problems. I used two threads and saved the reports in the current directory.

```bash
fastqc -t 2 ../../raw_data/*.fastq.gz -o .
```

I ran MultiQC to combine all of the individual FastQC reports into a single report so that the samples could be compared more easily.

```bash
multiqc .
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. I therefore counted the exact number of reads and bases and calculated the average read length for each FASTQ file.

```bash
for f in ../../raw_data/*.fastq.gz; do
  echo -ne "$(basename "$f")\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This command reports the filename, total number of reads, total number of bases, and mean read length for each FASTQ file.

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/01_fastqc/multiqc_report.html

For each biological sample, I added the R1 and R2 values together.

| Sample | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- |
| A | 1,609,300 | 241,395,000 | Problem free |
| B | 321,860 | 48,279,000 | Low coverage |
| C | 1,609,300 | 241,395,000 | Adapter and poly-G issues |
| D | 1,609,300 | 241,395,000 | Low read quality |

Sample A had a similar number of reads to Samples C and D and did not show the major quality problems intentionally included in the other samples, so I classified it as problem free. Sample B had only 321,860 paired reads in total compared with 1,609,300 reads for Samples A, C, and D, identifying it as the low-coverage sample. Sample C failed the FastQC adapter-content checks for both R1 and R2 and showed the adapter/poly-G problem. Sample D failed the per-base sequence-quality checks for both reads, identifying it as the low-quality sample.


## Step 2: Read Trimming and Filtering (fastp)

WARNING: Because these reads are simulated, fastp fails to identify that they need poly-G tail trimming. Turn that on with a flag.

ADVICE: Its easier to compare the reads pre and post trimming if you run multiqc on the results of fastqc of the trimmed files (and do not use the .json files from fastp).

### Commands

Comments 
I created a directory for the fastp trimming analysis and moved into it.

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2
mkdir -p analyses/02_fastp
cd analyses/02_fastp
```

I activated the `snps` Conda environment so that fastp, FastQC, and MultiQC were available.

```bash
conda activate snps
```

I confirmed that fastp was available in the environment.

```bash
which fastp
```

I ran fastp on Sample A to trim adapters and poly-G tails. I used the `-g` option to force poly-G trimming because the simulated reads do not trigger fastp's automatic poly-G detection.

```bash
fastp \
  -i ../../raw_data/Sample_A_R1.fastq.gz \
  -I ../../raw_data/Sample_A_R2.fastq.gz \
  -o Sample_A_R1.trimmed.fastq.gz \
  -O Sample_A_R2.trimmed.fastq.gz \
  -g \
  -h Sample_A_fastp.html \
  -j Sample_A_fastp.json \
  -w 2
```

I repeated the same trimming process for Sample B.

```bash
fastp \
  -i ../../raw_data/Sample_B_R1.fastq.gz \
  -I ../../raw_data/Sample_B_R2.fastq.gz \
  -o Sample_B_R1.trimmed.fastq.gz \
  -O Sample_B_R2.trimmed.fastq.gz \
  -g \
  -h Sample_B_fastp.html \
  -j Sample_B_fastp.json \
  -w 2
```

I repeated the same trimming process for Sample C.

```bash
fastp \
  -i ../../raw_data/Sample_C_R1.fastq.gz \
  -I ../../raw_data/Sample_C_R2.fastq.gz \
  -o Sample_C_R1.trimmed.fastq.gz \
  -O Sample_C_R2.trimmed.fastq.gz \
  -g \
  -h Sample_C_fastp.html \
  -j Sample_C_fastp.json \
  -w 2
```

I repeated the same trimming process for Sample D.

```bash
fastp \
  -i ../../raw_data/Sample_D_R1.fastq.gz \
  -I ../../raw_data/Sample_D_R2.fastq.gz \
  -o Sample_D_R1.trimmed.fastq.gz \
  -O Sample_D_R2.trimmed.fastq.gz \
  -g \
  -h Sample_D_fastp.html \
  -j Sample_D_fastp.json \
  -w 2
```

I checked that the trimmed FASTQ files were successfully created.

```bash
ls -lh *.trimmed.fastq.gz
```

I created a directory for FastQC results from the trimmed reads.

```bash
mkdir -p fastqc_trimmed
```

I ran FastQC on all trimmed FASTQ files to evaluate read quality after trimming.

```bash
fastqc -t 2 *.trimmed.fastq.gz -o fastqc_trimmed
```

I moved into the trimmed FastQC directory.

```bash
cd fastqc_trimmed
```

I ran MultiQC to combine the FastQC results from the trimmed reads into one report.

```bash
multiqc .
```

I then calculated the exact number of reads, total bases, and mean read length for each trimmed FASTQ file.

```bash
for f in ../*.trimmed.fastq.gz; do
  echo -ne "$(basename "$f")\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/02_fastp/fastqc_trimmed/multiqc_report_1.html`

For each sample, report R1 + R2. Use the reference genome size above to calculate coverage.
The exact trimmed-read counts and mean read lengths were:

```text
Sample_A_R1.trimmed.fastq.gz  804650  120685966  150.0
Sample_A_R2.trimmed.fastq.gz  804650  120685945  150.0
Sample_B_R1.trimmed.fastq.gz  160930  24138101   150.0
Sample_B_R2.trimmed.fastq.gz  160930  24138092   150.0
Sample_C_R1.trimmed.fastq.gz  804650  115769612  143.9
Sample_C_R2.trimmed.fastq.gz  804650  115669664  143.8
Sample_D_R1.trimmed.fastq.gz  804650  120667096  150.0
Sample_D_R2.trimmed.fastq.gz  804650  120667024  150.0
```

For each sample, I added the R1 and R2 read counts together.

| Sample | Reads before | Reads after | Mean length before | Mean length after |
| --- | --- | --- | --- | --- |
| A | 1,609,300  | 1,609,300  | 150.0  | 150.0  |
| B | 321,860  | 321,860  | 150.0  | 150.0 |
| C | 1,609,300  | 1,609,300  | 150.0  | 143.9 |
| D | 1,609,300  | 1,609,300  | 150.0  | 150.0  |

Sample A changed very little after trimming, which is consistent with it being the problem-free sample.

Sample B also changed very little after trimming. Its main issue was low coverage rather than poor read quality or adapter contamination.

Sample C showed the largest effect of trimming. The number of reads remained the same, but the mean read length decreased from 150 bp to about 143.9 bp. This is consistent with removal of adapter and poly-G sequence from the reads.

Sample D retained nearly all of its reads and had a mean read length close to 150 bp even after fastp. Its original issue was low sequence quality, and the trimming step did not fully correct that problem.

## Step 3: Alignment (bwa-mem2 + samtools)

I created a directory for the alignment results and moved into it.

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2
mkdir -p analyses/03_alignment
cd analyses/03_alignment
```

I activated the `snps` Conda environment so that bwa-mem2, samtools, and MultiQC were available.

```bash
conda activate snps
```

I confirmed that bwa-mem2 and samtools were available.

```bash
which bwa-mem2
which samtools
```

I aligned the trimmed paired-end reads from Sample A to the sacCer3 reference genome using bwa-mem2. I added a read group containing the sample name and piped the alignment directly to samtools sort to create a coordinate-sorted BAM file.

```bash
bwa-mem2 mem \
  -t 2 \
  -R '@RG\tID:Sample_A\tSM:Sample_A\tPL:ILLUMINA' \
  ../../ref/sacCer3.fa \
  ../02_fastp/Sample_A_R1.trimmed.fastq.gz \
  ../02_fastp/Sample_A_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -o Sample_A.sorted.bam
```

I indexed the sorted BAM file.

```bash
samtools index Sample_A.sorted.bam
```

I repeated the alignment and indexing for Sample B.

```bash
bwa-mem2 mem \
  -t 2 \
  -R '@RG\tID:Sample_B\tSM:Sample_B\tPL:ILLUMINA' \
  ../../ref/sacCer3.fa \
  ../02_fastp/Sample_B_R1.trimmed.fastq.gz \
  ../02_fastp/Sample_B_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -o Sample_B.sorted.bam

samtools index Sample_B.sorted.bam
```

I repeated the alignment and indexing for Sample C.

```bash
bwa-mem2 mem \
  -t 2 \
  -R '@RG\tID:Sample_C\tSM:Sample_C\tPL:ILLUMINA' \
  ../../ref/sacCer3.fa \
  ../02_fastp/Sample_C_R1.trimmed.fastq.gz \
  ../02_fastp/Sample_C_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -o Sample_C.sorted.bam

samtools index Sample_C.sorted.bam
```

I repeated the alignment and indexing for Sample D.

```bash
bwa-mem2 mem \
  -t 2 \
  -R '@RG\tID:Sample_D\tSM:Sample_D\tPL:ILLUMINA' \
  ../../ref/sacCer3.fa \
  ../02_fastp/Sample_D_R1.trimmed.fastq.gz \
  ../02_fastp/Sample_D_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -o Sample_D.sorted.bam

samtools index Sample_D.sorted.bam
```

I checked that the BAM files and BAM index files were created successfully.

```bash
ls -lh *.bam *.bai
```

I generated samtools flagstat reports to summarize mapping percentage and properly paired reads for each sample.

```bash
samtools flagstat Sample_A.sorted.bam > Sample_A.flagstat.txt
samtools flagstat Sample_B.sorted.bam > Sample_B.flagstat.txt
samtools flagstat Sample_C.sorted.bam > Sample_C.flagstat.txt
samtools flagstat Sample_D.sorted.bam > Sample_D.flagstat.txt
```

I generated additional samtools statistics for each alignment.

```bash
samtools stats Sample_A.sorted.bam > Sample_A.stats.txt
samtools stats Sample_B.sorted.bam > Sample_B.stats.txt
samtools stats Sample_C.sorted.bam > Sample_C.stats.txt
samtools stats Sample_D.sorted.bam > Sample_D.stats.txt
```

I combined the samtools statistics into a MultiQC report.

```bash
multiqc .
```

I calculated the mean sequencing depth across the entire reference genome for each sample.

```bash
for s in A B C D; do
  echo -n "Sample_${s} "
  samtools depth -a Sample_${s}.sorted.bam \
    | awk '{sum += $3; n++} END {printf "%.2f\n", sum/n}'
done
```

I also extracted the mapped and properly paired percentages from the flagstat results.

```bash
for s in A B C D; do
  echo "===== Sample_${s} ====="
  samtools flagstat Sample_${s}.sorted.bam | grep -E "mapped \(|properly paired"
done
```


### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/03_alignment/multiqc_report.html`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | 100.00% | 100.00% | 20.00 |
| B | 100.00% | 100.00% | 4.00 |
| C | 98.01% | 98.01% | 16.46 |
| D | 100.00% | 100.00% | 19.13 |

Sample A had complete mapping and approximately 20× mean sequencing depth, consistent with the sample being problem free.

Sample B also had 100% mapping and properly paired reads, but its mean depth was only 4×. This agrees with the low-coverage problem observed during the initial quality-control analysis. Although the reads that were present aligned well, there were far fewer reads available to support SNP calls.

Sample C had a slightly lower mapping and properly paired percentage of 98.01% and a mean depth of 16.46×. This is consistent with the adapter and poly-G contamination observed in the raw reads and the sequence removed during fastp trimming.

Sample D had nearly complete mapping and a mean depth of 19.13× despite having low sequence quality. This shows that poor base quality does not necessarily prevent reads from aligning to the reference genome, but it may still affect the reliability of SNP calls later in the pipeline.

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

I created a list containing the four sorted BAM files so that bcftools could call variants across all samples together.

```bash
ls ../03_alignment/*.bam > bam_list.txt
```

I checked the BAM list to confirm that all four samples were included.

```bash
cat bam_list.txt
```

I used `bcftools mpileup` to examine the aligned reads at each reference position and calculate genotype likelihoods. Reads with mapping quality below 5 were excluded. I included allelic depth, forward and reverse strand depth, total depth, and strand bias annotations. I piped the mpileup output directly into `bcftools call` to call variants across all four samples.

```bash
bcftools mpileup \
  -Ou \
  -q 5 \
  -b bam_list.txt \
  -f ../../ref/sacCer3.fa \
  -a AD,ADF,ADR,DP,SP | \
bcftools call \
  -m \
  -v \
  -Oz \
  -o test2.raw.vcf.gz
```

I generated a bcftools statistics report for the raw variant calls.

```bash
bcftools stats test2.raw.vcf.gz > test2.raw.stats.txt
```

### Results

bcftools stats report path and name:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.raw.stats.txt`

The raw VCF contained 4 samples and 4,920 SNPs.

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stringent filtering. These filters are different from the filters used previously in class.

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site-level mapping quality of less than 40.

I applied the gentle filter using `-e` to exclude sites that failed either threshold.

```bash
bcftools filter \
  -e 'QUAL<20 || INFO/DP<5' \
  -Oz \
  -o test2.gentle.vcf.gz \
  test2.raw.vcf.gz
```

I indexed the gentle-filtered VCF.

```bash
bcftools index test2.gentle.vcf.gz
```

I applied the stringent filter to exclude sites with low QUAL, low total site depth, or low mapping quality.

```bash
bcftools filter \
  -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' \
  -Oz \
  -o test2.stringent.vcf.gz \
  test2.raw.vcf.gz
```

I indexed the stringent-filtered VCF.

```bash
bcftools index test2.stringent.vcf.gz
```

I generated bcftools statistics for the gentle-filtered VCF.

```bash
bcftools stats test2.gentle.vcf.gz > test2.gentle.stats.txt
```

I generated bcftools statistics for the stringent-filtered VCF.

```bash
bcftools stats test2.stringent.vcf.gz > test2.stringent.stats.txt
```


### Results

bcftools stats report path and name for gentle filtering:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.gentle.stats.txt`

bcftools stats report path and name for stringent filtering:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.stringent.stats.txt`

| **VCF**   | **number of SNPs** |
| --------- | ------------------: |
| raw       | 4,920 |
| gentle    | 4,869 |
| stringent | 4,774 |

## Step 6: Evaluation Against the Truth Set

### Commands
I used the provided `evaluate_snps_v4.py` script and `truth_snps.vcf` truth set to evaluate the raw, gently filtered, and stringently filtered SNP calls.

```bash
mkdir -p ../05_evaluation
```

I evaluated the raw SNP calls.

```bash
python3 ../../check/evaluate_snps_v4.py \
  --truth ../../check/truth_snps.vcf \
  --calls test2.raw.vcf.gz \
  --all-samples \
  --tag raw \
  --outdir ../05_evaluation
```

I evaluated the gently filtered SNP calls.

```bash
python3 ../../check/evaluate_snps_v4.py \
  --truth ../../check/truth_snps.vcf \
  --calls test2.gentle.vcf.gz \
  --all-samples \
  --tag gentle \
  --outdir ../05_evaluation
```

I evaluated the stringently filtered SNP calls.

```bash
python3 ../../check/evaluate_snps_v4.py \
  --truth ../../check/truth_snps.vcf \
  --calls test2.stringent.vcf.gz \
  --all-samples \
  --tag strict \
  --outdir ../05_evaluation
```

## Directory structure

From the `analyses` folder that holds all of my analysis, I used:

```bash
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses
tree .
```

```text
.
├── 01_fastqc
│   ├── multiqc_data
│   ├── multiqc_report.html
│   ├── Sample_A_R1_fastqc.html
│   ├── Sample_A_R1_fastqc.zip
│   ├── Sample_A_R2_fastqc.html
│   ├── Sample_A_R2_fastqc.zip
│   ├── Sample_B_R1_fastqc.html
│   ├── Sample_B_R1_fastqc.zip
│   ├── Sample_B_R2_fastqc.html
│   ├── Sample_B_R2_fastqc.zip
│   ├── Sample_C_R1_fastqc.html
│   ├── Sample_C_R1_fastqc.zip
│   ├── Sample_C_R2_fastqc.html
│   ├── Sample_C_R2_fastqc.zip
│   ├── Sample_D_R1_fastqc.html
│   ├── Sample_D_R1_fastqc.zip
│   ├── Sample_D_R2_fastqc.html
│   └── Sample_D_R2_fastqc.zip
├── 02_fastp
│   ├── fastqc_trimmed
│   ├── Sample_A_fastp.html
│   ├── Sample_A_fastp.json
│   ├── Sample_A_R1.trimmed.fastq.gz
│   ├── Sample_A_R2.trimmed.fastq.gz
│   ├── Sample_B_fastp.html
│   ├── Sample_B_fastp.json
│   ├── Sample_B_R1.trimmed.fastq.gz
│   ├── Sample_B_R2.trimmed.fastq.gz
│   ├── Sample_C_fastp.html
│   ├── Sample_C_fastp.json
│   ├── Sample_C_R1.trimmed.fastq.gz
│   ├── Sample_C_R2.trimmed.fastq.gz
│   ├── Sample_D_fastp.html
│   ├── Sample_D_fastp.json
│   ├── Sample_D_R1.trimmed.fastq.gz
│   └── Sample_D_R2.trimmed.fastq.gz
├── 03_alignment
│   ├── multiqc_data
│   ├── multiqc_report.html
│   ├── Sample_A.flagstat.txt
│   ├── Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai
│   ├── Sample_A.stats.txt
│   ├── Sample_B.flagstat.txt
│   ├── Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai
│   ├── Sample_B.stats.txt
│   ├── Sample_C.flagstat.txt
│   ├── Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai
│   ├── Sample_C.stats.txt
│   ├── Sample_D.flagstat.txt
│   ├── Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai
│   └── Sample_D.stats.txt
├── 04_bcftools
│   ├── bam_list.txt
│   ├── test2.gentle.stats.txt
│   ├── test2.gentle.vcf.gz
│   ├── test2.gentle.vcf.gz.csi
│   ├── test2.raw.stats.txt
│   ├── test2.raw.vcf.gz
│   ├── test2.stringent.stats.txt
│   ├── test2.stringent.vcf.gz
│   └── test2.stringent.vcf.gz.csi
└── 05_evaluation
    ├── Sample_A_gentle_false_negatives.tsv
    ├── Sample_A_gentle_false_positives.tsv
    ├── Sample_A_gentle_genotype_confusion.tsv
    ├── Sample_A_raw_false_negatives.tsv
    ├── Sample_A_raw_false_positives.tsv
    ├── Sample_A_raw_genotype_confusion.tsv
    ├── Sample_A_strict_false_negatives.tsv
    ├── Sample_A_strict_false_positives.tsv
    ├── Sample_A_strict_genotype_confusion.tsv
    ├── Sample_B_gentle_false_negatives.tsv
    ├── Sample_B_gentle_false_positives.tsv
    ├── Sample_B_gentle_genotype_confusion.tsv
    ├── Sample_B_raw_false_negatives.tsv
    ├── Sample_B_raw_false_positives.tsv
    ├── Sample_B_raw_genotype_confusion.tsv
    ├── Sample_B_strict_false_negatives.tsv
    ├── Sample_B_strict_false_positives.tsv
    ├── Sample_B_strict_genotype_confusion.tsv
    ├── Sample_C_gentle_false_negatives.tsv
    ├── Sample_C_gentle_false_positives.tsv
    ├── Sample_C_gentle_genotype_confusion.tsv
    ├── Sample_C_raw_false_negatives.tsv
    ├── Sample_C_raw_false_positives.tsv
    ├── Sample_C_raw_genotype_confusion.tsv
    ├── Sample_C_strict_false_negatives.tsv
    ├── Sample_C_strict_false_positives.tsv
    ├── Sample_C_strict_genotype_confusion.tsv
    ├── Sample_D_gentle_false_negatives.tsv
    ├── Sample_D_gentle_false_positives.tsv
    ├── Sample_D_gentle_genotype_confusion.tsv
    ├── Sample_D_raw_false_negatives.tsv
    ├── Sample_D_raw_false_positives.tsv
    ├── Sample_D_raw_genotype_confusion.tsv
    ├── Sample_D_strict_false_negatives.tsv
    ├── Sample_D_strict_false_positives.tsv
    ├── Sample_D_strict_genotype_confusion.tsv
    └── summary_all_runs.tsv

10 directories, 191 files
```

### Results

| **Sample** | **Filter** | **TP** | **FP** | **FN** | **Precision** | **Recall** | **F1** |
| ---------- | ---------- | ------: | ------: | ------: | ------------: | ---------: | -----: |
| A | raw | 4875 | 0 | 125 | 1.0000 | 0.9750 | 0.9873 |
| A | gentle | 4864 | 0 | 136 | 1.0000 | 0.9728 | 0.9862 |
| A | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| B | raw | 4420 | 23 | 580 | 0.9948 | 0.8840 | 0.9361 |
| B | gentle | 4417 | 0 | 583 | 1.0000 | 0.8834 | 0.9381 |
| B | strict | 4346 | 0 | 654 | 1.0000 | 0.8692 | 0.9300 |
| C | raw | 4871 | 2 | 129 | 0.9996 | 0.9742 | 0.9867 |
| C | gentle | 4865 | 0 | 135 | 1.0000 | 0.9730 | 0.9863 |
| C | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| D | raw | 4858 | 15 | 142 | 0.9969 | 0.9716 | 0.9841 |
| D | gentle | 4850 | 1 | 150 | 0.9998 | 0.9700 | 0.9847 |
| D | strict | 4760 | 0 | 240 | 1.0000 | 0.9520 | 0.9754 |

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used:

Date generated:

Exact prompt:

Minimum one paragraph each.

> Three things it got right.

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

> How specifically would you assess the results of this pipeline for accuracy?

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

> What is the value of learning about a computational genomics task before using AI for it — or is there none?