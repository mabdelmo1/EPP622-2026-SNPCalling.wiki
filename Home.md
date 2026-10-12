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

## Assignment Analysis - Questions

### How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

The four samples differed in both read quantity and read quality, and these differences affected SNP calling in different ways. Samples A, C, and D each started with 1,609,300 reads, while Sample B had only 321,860 reads, approximately one-fifth as many. This difference was also apparent after alignment: Sample A had approximately 20× mean depth, Sample C had 16.46×, Sample D had 19.13×, but Sample B had only 4× mean depth. Sample B therefore represented primarily a **low-coverage problem**, rather than a poor mapping problem, because 100% of its reads mapped and were properly paired. In contrast, the major issue for Sample D was **low read quality**. It still had approximately 19× depth and nearly 100% mapping, but poor base-quality scores can make individual nucleotide observations less reliable. Sample C had adapter/poly-G contamination, and trimming reduced its mean read length and final depth to 16.46×, although it still retained enough good-quality sequence for strong variant calling. Sample A was the problem-free control and had both high read count and high-quality data.

Read count and read quality matter for SNP calling for different reasons. Low read count reduces sequencing depth, which decreases the number of independent observations supporting each allele. This is particularly problematic for heterozygous SNPs because, by chance, a low-depth site may contain only reads from one of the two alleles. This was evident in Sample B: its raw SNP recall was only 0.8840, substantially lower than the approximately 0.97 recall of the other samples, and its heterozygous recall was only 0.8368. In contrast, low read quality increases uncertainty in the bases themselves and can produce incorrect alternate bases, which can lead to false-positive SNP calls. Sample D illustrates this problem: despite having much higher coverage than Sample B, its raw call set contained 15 false positives. Therefore, having many reads is not sufficient if those reads contain unreliable bases, while high-quality reads are also limited if there are too few of them to adequately sample both alleles.

---

### What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when is it a bad idea? Think specifically about false positives vs false negatives.

Filtering improved the reliability of the SNP calls by removing variants with weak evidence, but it also demonstrated the tradeoff between **precision and recall**. The raw dataset contained 4,920 SNPs, which decreased to 4,869 after gentle filtering and 4,774 after stringent filtering. The gentle filter removed variants with QUAL < 20 or total site depth < 5, while the stringent filter used higher thresholds of QUAL < 30, total depth < 10, or mapping quality < 40. In general, filtering reduced false positives very effectively. For example, Sample B had 23 false positives in the raw calls, but gentle filtering reduced this to zero. Sample C went from two false positives to zero, and Sample D went from 15 false positives to only one. Thus, filtering was particularly useful for removing weak calls caused by low coverage, sequencing error, or other unreliable evidence.

However, filtering also removed true SNPs, increasing the number of false negatives. This effect was most obvious with stringent filtering. In Sample A, false negatives increased from 125 in the raw data to 136 after gentle filtering and then to 228 after stringent filtering. Sample C showed a similar pattern, increasing from 129 to 135 and then 228. Sample D increased from 142 false negatives in the raw data to 150 with gentle filtering and 240 with stringent filtering. Sample B, which already suffered from low coverage, was affected most strongly: its false negatives increased from 580 raw to 583 with gentle filtering and then 654 with stringent filtering. Therefore, although the strict filter produced a precision of 1.0000 for every sample by eliminating all false positives, it reduced recall because many real variants were also removed.

The original sequencing problems help explain these different outcomes. Sample B's main limitation was low coverage, so aggressive filtering was especially harmful because many true SNPs already had limited read support. Increasing the filtering thresholds removed additional true variants and further reduced its recall from 0.8840 in the raw data to 0.8692 after stringent filtering. Sample D had high coverage but poor read quality, so filtering was more beneficial for removing false positive calls generated by unreliable bases. Gentle filtering reduced Sample D's false positives from 15 to one while only increasing false negatives from 142 to 150, and its F1 score actually improved slightly from 0.9841 to 0.9847. Overall, the gentle filter gave the best balance between removing false positives and retaining true variants. Filtering is a good idea when weakly supported or error-prone calls need to be removed, especially when sequencing depth is sufficient. It becomes less useful when thresholds are so restrictive that they remove large numbers of true variants. This is particularly important for low-coverage data, where stringent filtering can convert an already limited amount of evidence into even more false negatives.

---

### Investigation of Two False Positives and Two False Negatives

I examined two false-positive and two false-negative calls in JBrowse2 to determine what specifically caused the incorrect SNP calls. I used the raw VCF together with the aligned BAM files so that I could compare the variant calls with the actual reads supporting each genomic position.

#### False Positive 1 — Sample B

**Sample:** B  
**Chromosome:** `NC_001136.10`  
**Coordinate:** `1,072,495`  
**Reference allele:** A  
**Alternate allele:** T  
**Called genotype:** 0/1  
**QUAL:** 4.15  
**Sample depth:** 1

<img width="959" height="560" alt="FP1" src="https://github.com/user-attachments/assets/99ac0429-982c-40a7-af47-00f541ab7a01" />

**Figure caption:** JBrowse2 view of the false-positive A→T SNP in Sample B at `NC_001136.10:1,072,495`. Only one read covers the position in Sample B, and that single read supports T rather than the reference A.

This false positive was caused by extremely weak sample-specific evidence. JBrowse2 showed that Sample B had only one read at this position, with zero reads supporting the reference A allele and one read supporting T. Although the total site depth across all four samples was high, Sample B itself had a depth of only one. The SNP also had a very low QUAL score of approximately 4.15. Therefore, the heterozygous call was essentially based on a single alternate observation, which is insufficient to confidently distinguish a real variant from a sequencing error. This SNP was removed by gentle filtering because its QUAL score was below 20. This example also demonstrates why site-level depth and individual-sample depth are different: other samples provided many reads at this genomic position, but the genotype for Sample B was supported by only one read.

---

#### False Positive 2 — Sample D

**Sample:** D  
**Chromosome:** `NC_001136.10`  
**Coordinate:** `13,644`  
**Reference allele:** C  
**Alternate allele:** T  
**Called genotype:** 1/1  
**QUAL:** 3.86  
**Site-level depth:** 1  
**Mapping quality:** 27


<img width="959" height="557" alt="FP2" src="https://github.com/user-attachments/assets/07cfac70-a431-4b3e-905d-208ebf5a5448" />

**Figure caption:** JBrowse2 view of the false-positive C→T SNP in Sample D at `NC_001136.10:13,644`. The VCF reports QUAL = 3.86, site-level DP = 1, and MQ = 27, demonstrating very weak evidence for the alternate allele.

This false positive was also caused by unreliable alternate-allele evidence. Although many reads can be seen aligned across the surrounding genomic region, the bcftools VCF retained only one high-quality base as evidence at this SNP, and that base supported the alternate T allele. The variant had a very low QUAL score of 3.86 and an MQ of only 27. Both measurements indicate low confidence in the call. This is consistent with the original quality problem observed for Sample D, which had poor base-quality scores despite relatively high sequencing depth. Therefore, high overall coverage did not prevent erroneous individual bases from generating false SNP evidence. Both the gentle and stringent filters appropriately removed this poorly supported call.

---

#### False Negative 1 — Sample B

**Sample:** B  
**Chromosome:** `NC_001133.9`  
**Coordinate:** `8,027`  
**Reference allele:** A  
**Alternate allele:** G  
**Truth genotype:** 0/1  
**Called genotype:** 0/0  
**Sample depth:** 3


<img width="959" height="563" alt="FN1" src="https://github.com/user-attachments/assets/7dbd433d-030d-4652-9a74-b08213f49543" />

**Figure caption:** JBrowse2 view of the false-negative A→G SNP in Sample B at `NC_001133.9:8,027`. Only three reads cover the site in Sample B, and all three support the reference A allele even though the truth genotype is heterozygous A/G.

This false negative provides a direct example of how low sequencing depth can cause **allelic dropout**. The truth set indicates that Sample B is heterozygous A/G at this site, but only three high-quality reads covered the position in Sample B. JBrowse2 showed that all three reads supported the reference A allele, while zero reads contained the alternate G allele. Consequently, bcftools had no evidence of the G allele in Sample B and called the genotype `0/0`. The SNP itself was strongly supported across the other samples, with a site QUAL of approximately 534, so this was not a poor SNP globally. Instead, it was specifically a Sample B genotyping failure caused by insufficient coverage. This example is consistent with Sample B's overall mean depth of only about 4× and its much lower heterozygous SNP recall.

---

#### False Negative 2 — Sample D

**Sample:** D  
**Chromosome:** `NC_001133.9`  
**Coordinate:** `160,949`  
**Reference allele:** G  
**Alternate allele:** A  
**Truth genotype:** 0/1


<img width="662" height="506" alt="FN2" src="https://github.com/user-attachments/assets/19eb772a-fe32-4180-927f-0eef4c076dba" />

**Figure caption:** JBrowse2 view of the false-negative G→A SNP in Sample D at `NC_001133.9:160,949`. Nineteen reads cover the position, but all 19 support the reference G allele and none support the true alternate A allele.

The second false negative had a different cause from the low-depth Sample B example. Sample D had adequate coverage at this position: JBrowse2 showed 19 reads covering the site. However, all 19 reads supported the reference G allele and none contained the alternate A allele, even though the truth genotype was heterozygous G/A. Therefore, bcftools had no evidence from the observed reads to call a variant and the position was absent from the raw SNP VCF. This is consistent with allelic dropout, but unlike Sample B, it cannot be explained simply by low sequencing depth. Sample D had poor overall sequence quality, which may have contributed to its variant-calling problems, but the JBrowse view alone cannot determine exactly why the alternate allele was absent. The evidence directly shows that the failure occurred because no A-supporting reads were observed at the site.

Overall, these four sites demonstrate two different mechanisms that affect SNP accuracy. False positives occurred when very weak alternate-allele evidence was interpreted as a variant, particularly when only one usable alternate observation was present. False negatives occurred when a true alternate allele was not represented in the observed reads. Low coverage clearly caused this problem in Sample B, while Sample D demonstrated that allelic dropout can also occur at a site with adequate total read depth. These examples explain why filtering can improve precision by removing weak false-positive calls, but also why overly strict filtering can reduce recall by eliminating true variants with limited evidence.

## AI Analysis - Pipeline Audit

**Model used:** ChatGPT Plus — GPT-5.6 Sol

**Date generated:** September 11, 2026

**Exact prompt:**  
"Write a complete short-read SNP-calling pipeline for a haploid fungal genome, starting from paired-end FASTQ files and ending with a filtered VCF file."

### Three things it got right.

The AI-generated pipeline got several important parts of the SNP-calling workflow correct. First, it proposed a logical overall workflow consisting of read cleaning with `fastp`, alignment with BWA-MEM2, BAM processing with samtools, and variant calling with `bcftools mpileup` followed by `bcftools call`. This closely matched the major stages that we later performed in the laboratory exercises. Second, it included a read group during alignment using the `SM` field. This is important because the sample name stored in the BAM read group is used by bcftools when identifying samples during variant calling. Third, it included multiple quality-control steps rather than treating variant calling as a single command. For example, it generated fastp reports, samtools flagstat and stats reports, calculated sequencing depth, indexed the BAM and VCF files, and generated final bcftools statistics. These steps were useful because the labs showed that it is necessary to evaluate read quality, read depth, mapping, and variant quality separately rather than assuming that a pipeline producing a VCF means that the results are accurate. The AI also correctly noted that filtering thresholds should not be treated as universal values and that coverage and allele-frequency distributions should be examined before choosing final cutoffs. :chatgpt-content-reference{index="1"} :chatgpt-content-reference{index="2"}

### Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

After completing the labs, I understand most of the overall pipeline, but there are still parts that I would want to investigate before using the AI-generated version in a real project. One is the decision to mark PCR or optical duplicates using `samtools markdup`. The command itself is understandable, but I would want to know when duplicate marking is necessary for a particular sequencing-library preparation and whether duplicate removal or marking could unintentionally remove real high-coverage biological signal. A second area is the allele-fraction filter of 0.90. The AI used this because the requested genome was haploid and assumed a clonal isolate, but I would want to examine the allele-frequency distribution before deciding that 0.90 is appropriate. Mixed cultures, contamination, copy-number differences, or unusual genomic regions could create allele fractions below this threshold even when a biological variant is real. A third area I would want to understand more deeply is the maximum-depth cutoff of approximately three times the genome-wide mean. I understand the idea that unusually high depth may indicate repetitive or collapsed regions, but I would not want to use a fixed rule without first examining the actual depth distribution of the dataset. The lab made it clear that filtering decisions should be based on the properties of the specific dataset rather than copied directly from a generic pipeline. The AI itself presented the depth, QUAL, and allele-fraction cutoffs as starting points rather than universal biological constants. :chatgpt-content-reference{index="3"} :chatgpt-content-reference{index="4"}

### How specifically would you assess the results of this pipeline for accuracy?

I would assess the pipeline at multiple stages instead of evaluating only the final VCF. First, I would examine the FASTQ quality before and after trimming using FastQC and MultiQC to determine whether problems such as low sequence quality, adapter contamination, poly-G tails, or unusually low read count were present. I would then evaluate the BAM files using mapping percentage, properly paired percentage, and mean sequencing depth. For the variant calls, I would compare raw and filtered VCF statistics and examine the distributions of QUAL, depth, and mapping quality. If a truth set were available, I would evaluate each sample by calculating true positives, false positives, false negatives, precision, recall, and F1 score. This was particularly informative in this assignment because filtering sometimes improved precision while reducing recall. For example, gentle filtering eliminated all 23 raw false positives in Sample B but slightly increased its false negatives from 580 to 583. Stringent filtering eliminated false positives but increased Sample B's false negatives to 654, demonstrating that a pipeline can appear cleaner after filtering while actually losing more true variants. I would also inspect representative false-positive and false-negative sites in JBrowse2 or IGV. Visual inspection allows me to determine whether errors are associated with extremely low coverage, poor alternate-allele support, mapping problems, or allelic dropout. Therefore, I would assess accuracy using both quantitative evaluation metrics and direct examination of the underlying read evidence rather than simply reporting the number of SNPs produced.

### What did the labs teach you that turned out to matter for evaluating the AI-generated code?

The labs taught me several details that were necessary to critically evaluate the AI-generated pipeline rather than simply trusting it. One important concept was the distinction between read count, sequencing depth, read quality, and mapping quality. Sample B demonstrated that reads can map extremely well while still providing inadequate coverage for reliable heterozygous SNP calling, whereas Sample D demonstrated that high read count does not compensate for poor base quality. The labs also taught me the difference between site-level `INFO/DP` and sample-level `FORMAT/DP`, which became important when interpreting filtering expressions and individual false-positive calls. Another important lesson was understanding how `bcftools mpileup` and `bcftools call` work together: mpileup summarizes evidence from aligned reads, while call turns that evidence into genotype and variant calls. I also learned that filtering is not automatically beneficial. Before the labs, a stricter filter might appear to be better simply because it removes low-confidence variants. The truth-set evaluation showed that stricter filtering can eliminate false positives while simultaneously creating many more false negatives. Finally, using JBrowse2 made it possible to connect the numerical metrics back to the reads themselves. For example, I could directly see a Sample B false negative where only three reads covered the site and all supported the reference allele. These experiences made it much easier to understand which parts of the AI pipeline were sensible and which assumptions would need to be checked before using it.

### What is the value of learning about a computational genomics task before using AI for it — or is there none?

Learning the computational genomics task before relying on AI is valuable because AI can generate a technically plausible pipeline without knowing whether all of its assumptions are appropriate for a particular dataset or experiment. The original AI pipeline was useful as a starting framework: it correctly included read cleaning, alignment, BAM processing, variant calling, normalization, filtering, and quality assessment. However, the pipeline was designed for the exact prompt it received, which specified a **haploid fungal genome and a single sample**. It therefore explicitly created a haploid sample file and expected genotypes of `0` or `1`, rather than diploid genotypes such as `0/0`, `0/1`, and `1/1`. :chatgpt-content-reference{index="5"} :chatgpt-content-reference{index="6"} Our class exercise, in contrast, used four samples together and the truth-set evaluator treated the genotypes as diploid. Without understanding ploidy, genotype representation, joint calling, depth, and filtering, it would be easy to copy an AI-generated workflow into a different experiment where its assumptions are inappropriate.

The main value of AI is therefore that it can accelerate pipeline development, explain commands, and provide a useful starting structure, but biological and computational knowledge is still needed to evaluate whether each decision makes sense. The labs showed me how to ask questions such as whether the coverage is sufficient, whether a threshold removes more false positives than true variants, whether the correct depth field is being filtered, and whether an apparent SNP is actually supported by the reads. Without that knowledge, I could determine whether a command runs, but I could not determine whether the resulting VCF is biologically or statistically trustworthy. For that reason, I think AI is most valuable after learning the fundamentals: it can make the work faster, but understanding the task is what allows me to recognize inappropriate assumptions and validate the results.