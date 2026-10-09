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

### Commands
Comments 

```
commands
```


### Results

MultiQC report path and name: `_______`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | \- | \- | \- |
| B | \- | \- | \- |
| C | \- | \- | \- |
| D | \- | \- | \- |

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

Comments 

```
commands
```

### Results

bcftools stats report path and name: `_______`

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stingent filtering. (WARNING: These are different filters than what we have seen in class.)

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

```bash
#filtering gentle
#filtering stringent
```

```bash
# bcftools stats on gentle
# bcftools stats on stringent
```

### Results

bcftools stats report path and name for gentle filtering: `_______`

bcftools stats report path and name: for stringent filtering: `_______`

| VCF | number of SNPs |
| --- | --- |
| raw | \- |
| gentle | \- |
| stringent | \- |

## Step 6: Evaluation Against the Truth Set

### Commands

Link to the provided evaluate_snps_v4.py and truth_snps.vcf. Find the precision, recall and F1 for gently filtered and stringently filtered SNP sets.

Example of how to run evaluate_snps_v4.py:

```bash
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls <yourvcffile> \
    --all-samples --tag strict --outdir outdir
```

```
code
```

## Directory structure

From `this folder` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```
#output of tree command:
```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | \- | \- | \- | \- | \- | \- |
| A | gentle | \- | \- | \- | \- | \- | \- |
| A | strict | \- | \- | \- | \- | \- | \- |
| B | raw | \- | \- | \- | \- | \- | \- |
| B | gentle | \- | \- | \- | \- | \- | \- |
| B | strict | \- | \- | \- | \- | \- | \- |
| C | raw | \- | \- | \- | \- | \- | \- |
| C | gentle | \- | \- | \- | \- | \- | \- |
| C | strict | \- | \- | \- | \- | \- | \- |
| D | raw | \- | \- | \- | \- | \- | \- |
| D | gentle | \- | \- | \- | \- | \- | \- |
| D | strict | \- | \- | \- | \- | \- | \- |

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