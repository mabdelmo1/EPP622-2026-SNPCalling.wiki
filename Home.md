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

Sample A had a similar number of reads to Samples C and D and did not show the major quality problems intentionally included in the other samples, so I classified it as problem free. Sample B had only 321,860 paired reads in total compared with 1,609,300 reads for Samples A, C, and D, identifying it as the low-coverage sample. Sample C failed the FastQC adapter-content checks for both R1 and R2. This sample corresponded to the adapter/poly-G problem in the simulated dataset.

## Step 2: Read Trimming and Filtering (fastp)

Because these reads are simulated, fastp does not automatically recognize that poly-G trimming is needed. I therefore used the `-g` option to force poly-G trimming.

### Commands

```bash
# Move to the Test 2 project directory and create a directory for fastp results.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2
mkdir -p analyses/02_fastp
cd analyses/02_fastp

# Activate the Conda environment containing fastp, FastQC, and MultiQC.
conda activate snps

# Confirm that fastp is available.
which fastp
```

I ran fastp separately on each paired-end sample. The `-g` option forces poly-G trimming, which was necessary because the simulated reads did not trigger fastp's automatic poly-G detection.

```bash
# Trim adapters and poly-G tails from Sample A.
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

```bash
# Trim adapters and poly-G tails from Sample B.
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

```bash
# Trim adapters and poly-G tails from Sample C.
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

```bash
# Trim adapters and poly-G tails from Sample D.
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
# Confirm that all trimmed FASTQ files were created.
ls -lh *.trimmed.fastq.gz
```

I then ran FastQC on the trimmed reads so that I could compare read quality before and after trimming.

```bash
# Create a directory for FastQC results from the trimmed reads.
mkdir -p fastqc_trimmed

# Run FastQC on all trimmed FASTQ files.
fastqc -t 2 *.trimmed.fastq.gz -o fastqc_trimmed
```

I combined the trimmed-read FastQC reports using MultiQC.

```bash
# Move into the trimmed-read FastQC directory.
cd fastqc_trimmed

# Combine the FastQC results into one MultiQC report.
multiqc .
```

I calculated the exact read count, total number of bases, and mean read length for each trimmed FASTQ file.

```bash
# Count reads and bases and calculate mean read length for each trimmed FASTQ file.
for f in ../*.trimmed.fastq.gz; do
  echo -ne "$(basename "$f")\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

The output was:

```text
Sample_A_R1.trimmed.fastq.gz  804650  120685966  150.0
Sample_A_R2.trimmed.fastq.gz  804650  120685945  150.0
Sample_B_R1.trimmed.fastq.gz  160930   24138101  150.0
Sample_B_R2.trimmed.fastq.gz  160930   24138092  150.0
Sample_C_R1.trimmed.fastq.gz  804650  115769612  143.9
Sample_C_R2.trimmed.fastq.gz  804650  115669664  143.8
Sample_D_R1.trimmed.fastq.gz  804650  120667096  150.0
Sample_D_R2.trimmed.fastq.gz  804650  120667024  150.0
```

I calculated the size of the reference genome from the FASTA index so that I could estimate sequencing coverage.

```bash
# Calculate the total reference genome size from the FASTA index.
awk '{sum += $2} END {print sum}' \
  /lustre/isaac24/proj/UTK0505/mabdelmo/test2/ref/sacCer3.fa.fai
```

The reference genome size was:

```text
12071326
```

Therefore, the reference genome size was **12,071,326 bp**.

I calculated approximate sequencing coverage after trimming using:

`coverage = total trimmed bases / reference genome size`

### Results

MultiQC report path and name:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/02_fastp/fastqc_trimmed/multiqc_report_1.html`

For each biological sample, I added the R1 and R2 read counts and base counts together.

| Sample | Reads before | Reads after | Mean length before | Mean length after | Coverage after trimming |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 1,609,300 | 1,609,300 | 150.0 | 150.0 | 20.00× |
| B | 321,860 | 321,860 | 150.0 | 150.0 | 4.00× |
| C | 1,609,300 | 1,609,300 | 150.0 | 143.9 | 19.17× |
| D | 1,609,300 | 1,609,300 | 150.0 | 150.0 | 19.99× |

Sample A changed very little after trimming and retained approximately 20.00× theoretical sequencing coverage, which is consistent with it being the problem-free sample.

Sample B also changed very little after trimming, but its theoretical sequencing coverage was only approximately 4.00×. This confirms that its main limitation was insufficient read quantity rather than adapter contamination or trimming-related sequence loss.

Sample C showed the largest effect of trimming. The number of reads remained unchanged, but the mean read length decreased from 150 bp to approximately 143.9 bp. Its theoretical coverage after trimming was approximately 19.17×. This is consistent with removal of adapter/poly-G sequence and other trimmed terminal bases.

Sample D retained almost all of its sequence and approximately 19.99× theoretical sequencing coverage. Therefore, its main problem was not insufficient sequence quantity, but poor base quality.

## Step 3: Alignment (bwa-mem2 + samtools)

After trimming, I aligned each pair of reads to the `sacCer3` reference genome using BWA-MEM2. I piped the alignments directly into `samtools sort` to produce coordinate-sorted BAM files and then indexed each BAM file for downstream analysis.

### Commands

```bash
# Move to the Test 2 project directory and create a directory for alignment results.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2
mkdir -p analyses/03_alignment
cd analyses/03_alignment

# Activate the Conda environment containing bwa-mem2, samtools, and MultiQC.
conda activate snps

# Confirm that bwa-mem2 and samtools are available.
which bwa-mem2
which samtools
```

I aligned Sample A to the reference genome. I included a read group containing the sample ID, sample name, and sequencing platform so that downstream programs could correctly identify the sample.

```bash
# Align the trimmed paired-end reads from Sample A and create a coordinate-sorted BAM file.
bwa-mem2 mem \
  -t 2 \
  -R '@RG\tID:Sample_A\tSM:Sample_A\tPL:ILLUMINA' \
  ../../ref/sacCer3.fa \
  ../02_fastp/Sample_A_R1.trimmed.fastq.gz \
  ../02_fastp/Sample_A_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -o Sample_A.sorted.bam

# Index the Sample A BAM file for random-access queries.
samtools index Sample_A.sorted.bam
```

I repeated the same alignment and indexing procedure for Sample B.

```bash
# Align the trimmed paired-end reads from Sample B and create a coordinate-sorted BAM file.
bwa-mem2 mem \
  -t 2 \
  -R '@RG\tID:Sample_B\tSM:Sample_B\tPL:ILLUMINA' \
  ../../ref/sacCer3.fa \
  ../02_fastp/Sample_B_R1.trimmed.fastq.gz \
  ../02_fastp/Sample_B_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -o Sample_B.sorted.bam

# Index the Sample B BAM file.
samtools index Sample_B.sorted.bam
```

I repeated the same procedure for Sample C.

```bash
# Align the trimmed paired-end reads from Sample C and create a coordinate-sorted BAM file.
bwa-mem2 mem \
  -t 2 \
  -R '@RG\tID:Sample_C\tSM:Sample_C\tPL:ILLUMINA' \
  ../../ref/sacCer3.fa \
  ../02_fastp/Sample_C_R1.trimmed.fastq.gz \
  ../02_fastp/Sample_C_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -o Sample_C.sorted.bam

# Index the Sample C BAM file.
samtools index Sample_C.sorted.bam
```

I repeated the same procedure for Sample D.

```bash
# Align the trimmed paired-end reads from Sample D and create a coordinate-sorted BAM file.
bwa-mem2 mem \
  -t 2 \
  -R '@RG\tID:Sample_D\tSM:Sample_D\tPL:ILLUMINA' \
  ../../ref/sacCer3.fa \
  ../02_fastp/Sample_D_R1.trimmed.fastq.gz \
  ../02_fastp/Sample_D_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -o Sample_D.sorted.bam

# Index the Sample D BAM file.
samtools index Sample_D.sorted.bam
```

I checked that all BAM and BAM index files had been created successfully.

```bash
# Confirm that the sorted BAM files and their index files were created.
ls -lh *.bam *.bai
```

I used `samtools flagstat` to summarize the mapping performance for each sample, including the percentage of mapped and properly paired reads.

```bash
# Generate alignment summary statistics for Sample A.
samtools flagstat Sample_A.sorted.bam > Sample_A.flagstat.txt

# Generate alignment summary statistics for Sample B.
samtools flagstat Sample_B.sorted.bam > Sample_B.flagstat.txt

# Generate alignment summary statistics for Sample C.
samtools flagstat Sample_C.sorted.bam > Sample_C.flagstat.txt

# Generate alignment summary statistics for Sample D.
samtools flagstat Sample_D.sorted.bam > Sample_D.flagstat.txt
```

I also generated more detailed alignment statistics using `samtools stats`.

```bash
# Generate detailed alignment statistics for all four samples.
samtools stats Sample_A.sorted.bam > Sample_A.stats.txt
samtools stats Sample_B.sorted.bam > Sample_B.stats.txt
samtools stats Sample_C.sorted.bam > Sample_C.stats.txt
samtools stats Sample_D.sorted.bam > Sample_D.stats.txt
```

I combined the samtools reports using MultiQC so that the alignment statistics could be compared across samples.

```bash
# Combine alignment QC results into one MultiQC report.
multiqc .
```

I calculated mean sequencing depth across the reference genome for each sample using `samtools depth -a`.

```bash
# Calculate mean aligned sequencing depth across the reference for each sample.
for s in A B C D; do
  echo -n "Sample_${s} "
  samtools depth -a Sample_${s}.sorted.bam \
    | awk '{sum += $3; n++} END {printf "%.2f\n", sum/n}'
done
```

I also extracted the mapped and properly paired percentages from each flagstat report.

```bash
# Display mapped and properly paired percentages for each sample.
for s in A B C D; do
  echo "===== Sample_${s} ====="
  samtools flagstat Sample_${s}.sorted.bam \
    | grep -E "mapped \(|properly paired"
done
```

### Results

MultiQC report path and name:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/03_alignment/multiqc_report.html`

| Sample | % mapped | % properly paired | Mean aligned depth |
| --- | ---: | ---: | ---: |
| A | 100.00% | 100.00% | 20.00× |
| B | 100.00% | 100.00% | 4.00× |
| C | 98.01% | 98.01% | 16.46× |
| D | 100.00% | 100.00% | 19.13× |

Sample A had 100% mapping and properly paired reads with approximately 20.00× mean aligned depth. This is consistent with Sample A being the problem-free sample.

Sample B also had 100% mapped and properly paired reads, but its mean depth was only approximately 4.00×. This confirms that Sample B's main problem was low sequencing coverage rather than poor alignment. The reads that were present mapped successfully, but there were far fewer reads available to provide evidence for SNP genotypes.

Sample C had the lowest mapping percentage at 98.01% and a mean aligned depth of 16.46×. Its theoretical sequence coverage after trimming was approximately 19.17×, so not all trimmed sequence contributed to usable aligned depth. This is consistent with Sample C having the adapter/poly-G problem identified during initial quality control and with sequence being removed during trimming.

Sample D had 100% mapping and approximately 19.13× mean aligned depth despite its low read-quality problem. This demonstrates that poor base quality does not necessarily prevent a read from being assigned to the correct genomic location. However, unreliable individual base calls can still affect downstream SNP calling even when overall mapping and coverage are high.

An important distinction from these results is that **mapping percentage and sequencing depth are different measurements**. Sample B illustrates this clearly: essentially all of its reads mapped successfully, but because it started with approximately one-fifth as many reads as Samples A, C, and D, its mean coverage remained only about 4×.

## Step 4: Variant Calling (bcftools mpileup + call)

After alignment, I used `bcftools mpileup` and `bcftools call` to identify SNPs jointly across Samples A, B, C, and D.

### Commands

```bash
# Move to the analyses directory and create a directory for variant calling.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses
mkdir -p 04_bcftools
cd 04_bcftools

# Activate the Conda environment containing bcftools.
conda activate snps

# Confirm that bcftools is available.
which bcftools
```

I created a text file containing the paths to the four sorted BAM files so that bcftools could call variants across all samples together.

```bash
# Create a list containing all four BAM files for joint variant calling.
ls ../03_alignment/*.bam > bam_list.txt

# Confirm that all four BAM files were included.
cat bam_list.txt
```

I used `bcftools mpileup` to examine the aligned reads at each genomic position and calculate genotype likelihoods. I excluded reads with mapping quality below 5 using `-q 5`. I also requested allele depth, forward- and reverse-strand allele depth, total depth, and strand-bias annotations.

The mpileup output was piped directly into `bcftools call`, which used the multiallelic caller (`-m`) and reported variant sites only (`-v`). The output was compressed as a VCF file.

```bash
# Jointly call variants across Samples A-D.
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

Because no explicit ploidy file was provided, bcftools assumed diploid genotypes for the samples. This was appropriate for the truth-set evaluation used in this exercise, which includes diploid genotypes such as `0/0`, `0/1`, and `1/1`.

I indexed the compressed raw VCF so that genomic regions could be accessed efficiently by downstream tools such as bcftools and JBrowse2.

```bash
# Index the raw compressed VCF for random-access queries and visualization.
bcftools index test2.raw.vcf.gz
```

I generated summary statistics for the raw variant calls.

```bash
# Generate bcftools summary statistics for the raw VCF.
bcftools stats test2.raw.vcf.gz > test2.raw.stats.txt
```

### Results

bcftools statistics report path and name:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.raw.stats.txt`

The raw VCF contained:

- **4 samples**
- **4,920 variant records**
- **4,920 SNPs**
- **0 indels**
- **0 MNPs**
- **0 other variant types**

All of the reported raw variants were therefore SNPs.

This was a joint variant call, meaning that evidence from all four samples was considered at each genomic position. A site can therefore be present in the VCF because one or more samples support a SNP even if another sample is called homozygous reference at the same position.

The main annotations requested from `bcftools mpileup` were:

- `AD` — allele depth for the reference and alternate alleles
- `ADF` — allele depth on the forward strand
- `ADR` — allele depth on the reverse strand
- `DP` — read depth
- `SP` — strand-bias statistic

These fields were useful later when investigating false-positive and false-negative calls.

An important distinction is that `INFO/DP` describes depth at the variant site across the joint call, while `FORMAT/DP` describes the depth for an individual sample. This difference became important when examining individual SNP errors later in the analysis.

## Step 5: Filtering (bcftools filter)

I applied two different hard-filtering strategies to the raw SNP calls so that I could compare how a gentle filter and a more stringent filter affected false positives, false negatives, precision, and recall.

The gentle filter excluded variants with either:

- `QUAL < 20`
- `INFO/DP < 5`

The stringent filter excluded variants with any of the following:

- `QUAL < 30`
- `INFO/DP < 10`
- `INFO/MQ < 40`

Here, `QUAL` represents confidence in the variant call, `INFO/DP` is the total site-level depth across the joint call, and `INFO/MQ` is the site-level mapping-quality annotation.

The `-e` option in `bcftools filter` means **exclude** records that satisfy the expression. Because the conditions are connected with `||`, a variant is removed if **any one** of the listed conditions is true.

### Commands

```bash
# Move to the bcftools analysis directory.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools

# Activate the Conda environment containing bcftools.
conda activate snps
```

I first applied the gentle filter.

```bash
# Apply gentle filtering by excluding variants with low QUAL or low total site depth.
bcftools filter \
  -e 'QUAL<20 || INFO/DP<5' \
  -Oz \
  -o test2.gentle.vcf.gz \
  test2.raw.vcf.gz
```

I indexed the gentle-filtered VCF.

```bash
# Index the gentle-filtered VCF for random-access queries.
bcftools index test2.gentle.vcf.gz
```

I then applied the more stringent filter.

```bash
# Apply stringent filtering by excluding variants with low QUAL,
# low total site depth, or low site-level mapping quality.
bcftools filter \
  -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' \
  -Oz \
  -o test2.stringent.vcf.gz \
  test2.raw.vcf.gz
```

I indexed the stringent-filtered VCF.

```bash
# Index the stringent-filtered VCF.
bcftools index test2.stringent.vcf.gz
```

I generated summary statistics for both filtered VCF files.

```bash
# Generate summary statistics for the gentle-filtered VCF.
bcftools stats test2.gentle.vcf.gz > test2.gentle.stats.txt

# Generate summary statistics for the stringent-filtered VCF.
bcftools stats test2.stringent.vcf.gz > test2.stringent.stats.txt
```

### Results

Gentle-filter statistics report:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.gentle.stats.txt`

Stringent-filter statistics report:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.stringent.stats.txt`

| VCF | Number of SNPs |
| --- | ---: |
| Raw | 4,920 |
| Gentle | 4,869 |
| Stringent | 4,774 |

The gentle filter removed **51 SNPs** from the raw call set:

`4,920 - 4,869 = 51`

The stringent filter removed **146 SNPs** from the raw call set:

`4,920 - 4,774 = 146`

As expected, the stringent filter removed more variants because it required higher variant quality, greater site depth, and adequate mapping quality.

However, the number of variants removed alone does not indicate whether filtering improved accuracy. Some removed records may be false positives, while others may be true SNPs. I therefore evaluated the raw, gentle, and stringent call sets against the provided truth set in the next step.

An important point is that these filters use **site-level** annotations. For example, `INFO/DP` represents the total depth at the variant site across the joint call, rather than the read depth of a single sample. Therefore, a site can pass the depth filter even if one individual sample has very low `FORMAT/DP`.
## Step 6: Evaluation Against the Truth Set

I evaluated the raw, gently filtered, and stringently filtered SNP calls against the provided truth set using the instructor-provided `evaluate_snps_v4.py` script. This allowed me to determine how many SNPs were correctly identified, incorrectly called, or missed for each sample.

### Commands

```bash
# Move to the bcftools analysis directory.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools

# Create a directory for truth-set evaluation outputs.
mkdir -p ../05_evaluation
```

I first evaluated the raw SNP calls.

```bash
# Compare the raw SNP calls with the known truth set for all four samples.
python3 ../../check/evaluate_snps_v4.py \
  --truth ../../check/truth_snps.vcf \
  --calls test2.raw.vcf.gz \
  --all-samples \
  --tag raw \
  --outdir ../05_evaluation
```

I then evaluated the gently filtered SNP calls.

```bash
# Compare the gentle-filtered SNP calls with the truth set.
python3 ../../check/evaluate_snps_v4.py \
  --truth ../../check/truth_snps.vcf \
  --calls test2.gentle.vcf.gz \
  --all-samples \
  --tag gentle \
  --outdir ../05_evaluation
```

Finally, I evaluated the stringently filtered SNP calls.

```bash
# Compare the stringent-filtered SNP calls with the truth set.
# I used the tag "strict" for these output files.
python3 ../../check/evaluate_snps_v4.py \
  --truth ../../check/truth_snps.vcf \
  --calls test2.stringent.vcf.gz \
  --all-samples \
  --tag strict \
  --outdir ../05_evaluation
```

The stringent-filtered VCF was evaluated using the tag `strict`, so the corresponding evaluation files contain `strict` in their filenames.

### Evaluation metrics

The evaluator reports several statistics:

- **True positive (TP):** a SNP that is present in the truth set and was correctly detected.
- **False positive (FP):** a SNP that was called but is not present in the truth set.
- **False negative (FN):** a true SNP that was missed or incorrectly genotyped.
- **Precision:** the fraction of called SNPs that are correct. High precision means few false positives.
- **Recall:** the fraction of true SNPs that were successfully detected. High recall means few false negatives.
- **F1 score:** a combined measure that balances precision and recall.

### Directory structure

From the main analyses directory, I used:

```bash
# Move to the analyses directory and display the complete output structure.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses
tree .
```

I pasted the complete output of `tree .` below.

**IMPORTANT:** Replace the directory tree below with the final literal output of `tree .` from the cluster after all files have been created.

```text
PASTE FINAL TREE OUTPUT HERE
```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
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

The truth-set evaluation showed that the samples responded differently to filtering because their original sequencing problems were different.

Sample A already had perfect precision in the raw calls, with zero false positives. Filtering therefore provided little benefit for Sample A and mainly increased false negatives, from 125 in the raw calls to 136 after gentle filtering and 228 after stringent filtering. Its F1 score consequently decreased from 0.9873 to 0.9767 with the strict filter.

Sample B had the poorest recall because of its low sequencing depth. In the raw call set, Sample B had 23 false positives and 580 false negatives, with a recall of only 0.8840. Gentle filtering removed all 23 false positives while increasing false negatives by only three, from 580 to 583. Its F1 score therefore improved slightly from 0.9361 to 0.9381. In contrast, stringent filtering increased the number of false negatives to 654 and reduced recall to 0.8692, showing that aggressive filtering was harmful for this low-coverage sample.

Sample C performed almost as well as the problem-free Sample A. It had only two false positives and 129 false negatives in the raw calls. Gentle filtering removed both false positives while increasing false negatives only slightly to 135. This indicates that the adapter/poly-G contamination was largely mitigated by trimming and did not cause a major loss of SNP-calling accuracy.

Sample D had high coverage but poor read quality. Its raw call set contained 15 false positives, compared with zero in Sample A and only two in Sample C. Gentle filtering reduced these false positives from 15 to one while increasing false negatives only from 142 to 150. Its F1 score therefore improved slightly from 0.9841 to 0.9847. This pattern is consistent with weak or unreliable sequence evidence contributing to some false-positive calls. However, stringent filtering increased Sample D's false negatives to 240 and reduced the F1 score to 0.9754.

Overall, the gentle filter gave the best balance between removing false positives and retaining true variants. The stringent filter achieved perfect precision for all samples, but it did so at the cost of substantially lower recall and many additional false negatives.

## Directory structure

From the analyses folder that holds all of my analysis, I used:

```bash
# Move to the main analyses directory and display the complete analysis directory structure.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses
tree .
```

The complete directory structure was:

```text
├── 01_fastqc
│   ├── multiqc_data
│   │   ├── fastqc_adapter_content_plot.txt
│   │   ├── fastqc_overrepresented_sequences_plot.txt
│   │   ├── fastqc_per_base_n_content_plot.txt
│   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   ├── fastqc_sequence_counts_plot.txt
│   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   ├── fastqc-status-check-heatmap.txt
│   │   ├── fastqc_top_overrepresented_sequences_table.txt
│   │   ├── llms-full.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_fastqc.txt
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_software_versions.txt
│   │   └── multiqc_sources.txt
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
│   │   ├── multiqc_data
│   │   │   ├── fastqc_adapter_content_plot.txt
│   │   │   ├── fastqc_overrepresented_sequences_plot.txt
│   │   │   ├── fastqc_per_base_n_content_plot.txt
│   │   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   │   ├── fastqc_sequence_counts_plot.txt
│   │   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   │   ├── fastqc_sequence_length_distribution_plot.txt
│   │   │   ├── fastqc-status-check-heatmap.txt
│   │   │   ├── fastqc_top_overrepresented_sequences_table.txt
│   │   │   ├── llms-full.txt
│   │   │   ├── multiqc_citations.txt
│   │   │   ├── multiqc_data.json
│   │   │   ├── multiqc_fastqc.txt
│   │   │   ├── multiqc_general_stats.txt
│   │   │   ├── multiqc.log
│   │   │   ├── multiqc.parquet
│   │   │   ├── multiqc_software_versions.txt
│   │   │   └── multiqc_sources.txt
│   │   ├── multiqc_data_1
│   │   │   ├── fastqc_adapter_content_plot.txt
│   │   │   ├── fastqc_overrepresented_sequences_plot.txt
│   │   │   ├── fastqc_per_base_n_content_plot.txt
│   │   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   │   ├── fastqc_sequence_counts_plot.txt
│   │   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   │   ├── fastqc_sequence_length_distribution_plot.txt
│   │   │   ├── fastqc-status-check-heatmap.txt
│   │   │   ├── fastqc_top_overrepresented_sequences_table.txt
│   │   │   ├── llms-full.txt
│   │   │   ├── multiqc_citations.txt
│   │   │   ├── multiqc_data.json
│   │   │   ├── multiqc_fastqc.txt
│   │   │   ├── multiqc_general_stats.txt
│   │   │   ├── multiqc.log
│   │   │   ├── multiqc.parquet
│   │   │   ├── multiqc_software_versions.txt
│   │   │   └── multiqc_sources.txt
│   │   ├── multiqc_report_1.html
│   │   ├── multiqc_report.html
│   │   ├── Sample_A_R1.trimmed_fastqc.html
│   │   ├── Sample_A_R1.trimmed_fastqc.zip
│   │   ├── Sample_A_R2.trimmed_fastqc.html
│   │   ├── Sample_A_R2.trimmed_fastqc.zip
│   │   ├── Sample_B_R1.trimmed_fastqc.html
│   │   ├── Sample_B_R1.trimmed_fastqc.zip
│   │   ├── Sample_B_R2.trimmed_fastqc.html
│   │   ├── Sample_B_R2.trimmed_fastqc.zip
│   │   ├── Sample_C_R1.trimmed_fastqc.html
│   │   ├── Sample_C_R1.trimmed_fastqc.zip
│   │   ├── Sample_C_R2.trimmed_fastqc.html
│   │   ├── Sample_C_R2.trimmed_fastqc.zip
│   │   ├── Sample_D_R1.trimmed_fastqc.html
│   │   ├── Sample_D_R1.trimmed_fastqc.zip
│   │   ├── Sample_D_R2.trimmed_fastqc.html
│   │   └── Sample_D_R2.trimmed_fastqc.zip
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
│   │   ├── llms-full.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_samtools_flagstat.txt
│   │   ├── multiqc_samtools_stats.txt
│   │   ├── multiqc_software_versions.txt
│   │   ├── multiqc_sources.txt
│   │   ├── samtools_alignment_plot.txt
│   │   ├── samtools-flagstat-pct-table.txt
│   │   ├── samtools-flagstat-table.txt
│   │   ├── samtools_insert_size.txt
│   │   └── samtools-stats-dp.txt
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
│   ├── test2.raw.vcf.gz.csi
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

10 directories, 192 files
```

## Assignment Analysis - Questions

### How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

The four samples differed in both read quantity and read quality, and these differences affected SNP calling in different ways. Samples A, C, and D each started with 1,609,300 total reads across R1 and R2, corresponding to 804,650 read pairs, while Sample B had only 321,860 total reads, corresponding to 160,930 read pairs. Sample B therefore had approximately one-fifth as much sequencing data as Samples A, C, and D. This was reflected after alignment: Sample A had approximately 20.00× mean depth, Sample C had 16.46×, Sample D had 19.13×, but Sample B had only 4.00× mean depth. Sample B's main problem was therefore low sequencing coverage rather than poor alignment, because 100% of its reads mapped and were properly paired. In contrast, Sample D had a normal read count and approximately 19× mean depth but showed poor read quality during FastQC. Sample C had adapter/poly-G contamination, and trimming shortened its reads before alignment. Sample A had both high read quantity and no major QC problem and therefore served as the problem-free sample. :chatgpt-content-reference{index="0"} :chatgpt-content-reference{index="1"}

Read count and read quality matter for SNP calling for different reasons. Low read count reduces depth, meaning fewer independent observations are available at each genomic position. This is especially important for heterozygous SNPs because, at low depth, one allele may not be sampled at all. Sample B illustrates this clearly: its raw recall was only 0.8840, much lower than the approximately 0.97 recall of Samples A, C, and D, and many of its missed variants were consistent with insufficient allele sampling. Poor read quality creates a different problem because individual nucleotide observations become less reliable. A read may still align correctly while containing an incorrect base that can resemble an alternate allele. Sample D is consistent with this pattern: despite high mapping and coverage, it had 15 false positives in the raw call set. Therefore, high read quantity cannot compensate for unreliable base calls, while high-quality reads are also limited if there are too few of them to adequately sample both alleles. :chatgpt-content-reference{index="2"}

---

### What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when is it a bad idea? Think specifically about false positives vs false negatives.

Filtering improved the reliability of some SNP calls by removing variants with weak evidence, but it also showed the tradeoff between precision and recall. The raw VCF contained 4,920 SNPs, the gentle filter retained 4,869 SNPs, and the stringent filter retained 4,774 SNPs. The gentle filter excluded sites with `QUAL < 20` or `INFO/DP < 5`, while the stringent filter excluded sites with `QUAL < 30`, `INFO/DP < 10`, or `INFO/MQ < 40`. In general, filtering was effective at reducing false positives. Sample B went from 23 false positives in the raw calls to zero after gentle filtering. Sample C went from two false positives to zero, and Sample D went from 15 false positives to only one. This shows that moderate filtering can remove many weak or unreliable calls. :chatgpt-content-reference{index="3"} :chatgpt-content-reference{index="4"}

The drawback is that filtering can also remove true variants and therefore increase false negatives. This was most obvious with the stringent filter. In Sample A, false negatives increased from 125 in the raw data to 136 after gentle filtering and then to 228 after stringent filtering. Sample C increased from 129 to 135 and then to 228, while Sample D increased from 142 to 150 and then to 240. Sample B already had many false negatives because of its low coverage, and stringent filtering increased them further from 580 in the raw calls to 654. Although the stringent filter gave a precision of 1.0000 for all samples, it reduced recall substantially because many real variants were removed. :chatgpt-content-reference{index="5"}

The original sequencing problems help explain why the samples responded differently. Sample B's main limitation was low coverage, so aggressive filtering was especially harmful because many true variants already had limited read support. Gentle filtering was useful for Sample B because it removed all 23 false positives while increasing false negatives by only three, and its F1 score improved slightly from 0.9361 to 0.9381. Stringent filtering, however, reduced its recall from 0.8840 to 0.8692 and lowered the F1 score to 0.9300. Sample D had high coverage but poor sequence quality, and gentle filtering was particularly effective at removing false-positive calls that were consistent with weak or unreliable evidence. Its false positives decreased from 15 to one, while false negatives increased only from 142 to 150, causing the F1 score to improve slightly from 0.9841 to 0.9847. Overall, filtering is beneficial when the thresholds remove substantially more erroneous calls than true variants. It becomes harmful when the criteria are too aggressive relative to the quality and coverage of the dataset, because true variants are then lost faster than false positives are removed. In this dataset, the gentle filter generally gave the best compromise between precision and recall. :chatgpt-content-reference{index="6"}

---

### Investigation of Two False Positives and Two False Negatives

I examined two false-positive and two false-negative calls using JBrowse2. I viewed the aligned BAM files together with the raw VCF so that I could compare the genotype calls with the underlying read evidence.

#### False Positive 1 — Sample B

**Sample:** B  
**Chromosome:** `NC_001136.10`  
**Coordinate:** `1,072,495`  
**Reference allele:** A  
**Alternate allele:** T  
**Called genotype:** `0/1`  
**QUAL:** 4.15  
**Sample-specific depth:** 1

<img width="959" height="560" alt="FP1" src="https://github.com/user-attachments/assets/45f6cb52-da14-4592-bd4d-53384b51e73d" />

**Figure caption:** JBrowse2 view of the false-positive A→T SNP in Sample B at `NC_001136.10:1,072,495`. Only one read covers the position in Sample B, and that single read supports the alternate T allele.

This false positive was caused by extremely weak sample-specific evidence. JBrowse2 showed that Sample B had only one read at this position, with zero reads supporting the reference A allele and one read supporting the alternate T allele. Although the site had high total depth across the joint call, Sample B's individual `FORMAT/DP` was only one. The variant also had a very low QUAL score of approximately 4.15. Therefore, the heterozygous call for Sample B was effectively based on a single alternate observation, which is not enough evidence to confidently distinguish a true SNP from a sequencing error. The gentle filter removed this site because its QUAL value was below 20. This example also demonstrates the difference between site-level `INFO/DP` and sample-level `FORMAT/DP`: the genomic site had many reads overall, but Sample B's genotype was supported by only one usable read. :chatgpt-content-reference{index="7"}

---

#### False Positive 2 — Sample D

**Sample:** D  
**Chromosome:** `NC_001136.10`  
**Coordinate:** `13,644`  
**Reference allele:** C  
**Alternate allele:** T  
**Called genotype:** `1/1`  
**QUAL:** 3.86  
**Site-level depth:** 1  
**Mapping quality:** 27

<img width="959" height="557" alt="FP2" src="https://github.com/user-attachments/assets/17b50d19-bfaf-45ea-ae26-365b01737678" />


**Figure caption:** JBrowse2 view of the false-positive C→T SNP in Sample D at `NC_001136.10:13,644`. The VCF reports QUAL = 3.86, site-level DP = 1, and MQ = 27, indicating very weak evidence for the alternate allele.

This false positive was also caused by weak variant evidence. Although multiple alignments were visible in the surrounding region in JBrowse2, bcftools recorded only one high-quality base in the variant evidence at this position, giving `INFO/DP = 1`. The site also had a very low QUAL score of 3.86 and a mapping-quality value of 27. These values indicate low confidence in the SNP call. This is consistent with Sample D's original poor read-quality problem, although the browser view alone does not prove that poor sequence quality was the sole cause. Both the gentle and stringent filters removed this poorly supported call. :chatgpt-content-reference{index="8"}

---

#### False Negative 1 — Sample B

**Sample:** B  
**Chromosome:** `NC_001133.9`  
**Coordinate:** `8,027`  
**Reference allele:** A  
**Alternate allele:** G  
**Truth genotype:** `0/1`  
**Called genotype:** `0/0`  
**Sample-specific depth:** 3

<img width="959" height="563" alt="FN1" src="https://github.com/user-attachments/assets/588615cf-b823-48e2-a997-1b0965ceef09" />

**Figure caption:** JBrowse2 view of the false-negative A→G SNP in Sample B at `NC_001133.9:8,027`. Only three reads cover the position in Sample B, and all three support the reference A allele even though the truth genotype is heterozygous A/G.

This false negative is a clear example of allelic dropout caused by low sequencing depth. The truth set indicates that Sample B is heterozygous A/G at this position, but JBrowse2 showed only three reads covering the site and all three supported the reference A allele. No reads supporting the alternate G allele were observed, so bcftools called Sample B homozygous reference (`0/0`). The site itself was strongly supported across the other samples and had a high overall QUAL value, showing that this was not a poor SNP globally. Instead, it was a sample-specific genotyping failure caused by insufficient coverage in Sample B. This is consistent with Sample B's mean depth of only about 4× and its lower overall recall. :chatgpt-content-reference{index="9"}

---

#### False Negative 2 — Sample D

**Sample:** D  
**Chromosome:** `NC_001133.9`  
**Coordinate:** `160,949`  
**Reference allele:** G  
**Alternate allele:** A  
**Truth genotype:** `0/1`

<img width="662" height="506" alt="FN2" src="https://github.com/user-attachments/assets/afc1e2dd-1e43-410a-b6ca-c864d158b829" />

**Figure caption:** JBrowse2 view of the false-negative G→A SNP in Sample D at `NC_001133.9:160,949`. Nineteen reads cover the position, but all 19 support the reference G allele and none support the true alternate A allele.

This false negative differed from the Sample B example because the site did not have low total read depth. JBrowse2 showed 19 reads covering the position in Sample D, but all 19 supported the reference G allele and none supported the alternate A allele. The immediate cause of the false negative was therefore failure to observe the alternate allele in the aligned reads. Because no A-supporting reads were present, bcftools had no evidence from the observed reads to call the true heterozygous G/A genotype, and the site was absent from the raw SNP VCF. This can be described as allele dropout at the observed-read level, but the browser view alone does not establish why the alternate allele was absent. Sample D had poor overall read quality, which may have contributed to its variant-calling errors, but this individual site does not prove that poor quality was the specific cause. :chatgpt-content-reference{index="10"}

Overall, these four examples illustrate two different mechanisms of SNP-calling error. The false positives occurred when extremely weak alternate-allele evidence was interpreted as a variant. In contrast, the false negatives occurred because the true alternate allele was not represented in the reads available to the caller. Low sequencing depth clearly explains this in Sample B, while Sample D shows that failure to observe the alternate allele can also occur at a site with apparently adequate coverage. These examples also demonstrate why filtering often improves precision by removing weak false-positive calls but can reduce recall if true variants with limited evidence are removed.

## AI Analysis - Pipeline Audit

**Model used:** ChatGPT Plus — GPT-5.6 Sol

**Date generated:** September 11, 2026

**Exact prompt:**  
"Write a complete short-read SNP-calling pipeline for a haploid fungal genome, starting from paired-end FASTQ files and ending with a filtered VCF file."

### Three things it got right.

The AI-generated pipeline got several important parts of the SNP-calling workflow correct. First, it proposed a logical overall workflow consisting of read cleaning with `fastp`, alignment with BWA-MEM2, BAM processing with samtools, and variant calling with `bcftools mpileup` followed by `bcftools call`. This closely matched the major stages that we later performed in the laboratory exercises. Second, it included a read group during alignment using the `SM` field. This is important because the sample name stored in the BAM read group is used by downstream programs to identify samples correctly during variant calling. Third, it included multiple quality-control steps rather than treating variant calling as a single command. For example, it generated fastp reports, samtools flagstat and stats reports, calculated sequencing depth, indexed BAM and VCF files, and generated bcftools statistics. These were useful choices because the labs showed that read quality, read depth, mapping quality, and variant quality all need to be evaluated separately rather than assuming that a pipeline is accurate simply because it produces a VCF. The AI also correctly stated that filtering thresholds such as QUAL, depth, and allele fraction should not be treated as universal constants and should be evaluated using the characteristics of the actual dataset.

### Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

After completing the labs, I understand most of the overall pipeline, but there are still parts that I would want to investigate more before using the AI-generated workflow in a real project. One is the decision to mark PCR or optical duplicates with `samtools markdup`. I understand what duplicate marking does, but I would want to know when it is appropriate for a particular library preparation and whether marking or removing duplicates could incorrectly eliminate genuine high-coverage biological signal. A second area is the alternate-allele fraction filter of 0.90. The AI used this because the prompt specified a haploid fungal genome and assumed a clonal isolate, but I would want to inspect the allele-frequency distribution before deciding that 0.90 is an appropriate cutoff. Mixed cultures, contamination, duplicated genomic regions, or unexpected ploidy could result in lower allele fractions even when a biological variant is real. A third area I would want to understand more deeply is the maximum-depth cutoff of approximately three times the genome-wide mean depth. I understand the reasoning that extremely high coverage can indicate repetitive or collapsed regions, but I would not want to apply a fixed rule without first examining the actual depth distribution of the dataset. The labs showed that filtering thresholds should be evaluated in the context of the specific sequencing data rather than copied automatically from a generic pipeline.

### How specifically would you assess the results of this pipeline for accuracy?

I would assess the accuracy of the pipeline at multiple stages instead of evaluating only the final filtered VCF. First, I would examine the raw and trimmed FASTQ files using FastQC and MultiQC to identify problems such as poor base quality, adapter contamination, poly-G sequence, unusual read counts, or major sequence-quality differences between samples. I would then evaluate the aligned BAM files using mapping percentage, properly paired percentage, and mean sequencing depth. These measurements would help determine whether errors are caused by insufficient sequencing quantity, poor read quality, or alignment problems.

For the variant calls, I would compare raw and filtered VCF statistics and examine metrics such as QUAL, depth, and mapping quality. If a truth set were available, I would directly calculate true positives, false positives, false negatives, precision, recall, and F1 score. This assignment showed why that is important. For example, Sample B had 23 false positives and 580 false negatives in the raw call set. Gentle filtering removed all 23 false positives while increasing the number of false negatives by only three, producing a slight improvement in F1 score from 0.9361 to 0.9381. However, stringent filtering increased the false negatives to 654 and reduced the F1 score to 0.9300. Therefore, a filtered VCF may appear cleaner while actually losing a substantial number of true variants. I would also inspect representative false-positive and false-negative sites in JBrowse2 or IGV so that the numerical results could be compared with the underlying reads. This would help determine whether individual errors are caused by low depth, lack of alternate-allele support, weak mapping, or other problems. I would therefore assess pipeline accuracy using both quantitative performance metrics and direct inspection of the sequencing evidence.

### What did the labs teach you that turned out to matter for evaluating the AI-generated code?

The labs taught me several concepts that were necessary for evaluating the AI-generated pipeline rather than simply running it. One important lesson was the difference between read count, sequencing depth, read quality, and mapping quality. Sample B showed that reads can map extremely well while still providing insufficient coverage for reliable SNP genotyping. It had 100% mapping but only approximately 4× mean depth and had the lowest recall of the four samples. Sample D demonstrated the opposite problem: it had approximately 19× depth and 100% mapping but poor read quality, and it produced more raw false positives than the high-quality control sample.

The labs also taught me the difference between site-level and sample-level annotations in a VCF. In particular, `INFO/DP` describes depth at the site across the joint call, while `FORMAT/DP` describes depth for an individual sample. This became important during the false-positive investigation because a site could have high overall depth while one sample's genotype was supported by only a single read. I also learned how `bcftools mpileup` and `bcftools call` work together: mpileup summarizes the aligned read evidence and calculates genotype likelihoods, while call converts that evidence into SNP and genotype calls. Finally, the truth-set evaluation showed that filtering is not automatically beneficial. Increasing stringency reduced false positives but also increased false negatives and reduced recall. These lessons made it possible to evaluate whether each AI-generated step was appropriate instead of assuming that a command was correct simply because it ran successfully.

### What is the value of learning about a computational genomics task before using AI for it — or is there none?

Learning the computational genomics task before relying on AI is valuable because AI can generate a technically reasonable pipeline without knowing whether all of its assumptions are appropriate for the actual biological experiment. The original AI pipeline was useful as a starting framework because it correctly included read preprocessing, alignment, BAM processing, variant calling, normalization, filtering, and quality assessment. However, it was designed specifically for the prompt that requested a **haploid fungal genome**. As a result, it explicitly configured bcftools for haploid genotypes, where expected genotype values would be `0` or `1` rather than diploid genotypes such as `0/0`, `0/1`, and `1/1`.

The AI pipeline was therefore not wrong to use haploid calling, because haploidy was explicitly requested in the original prompt. The problem would occur if I reused that workflow unchanged for a dataset that should be analyzed as diploid. In this class exercise, the four samples were evaluated using diploid genotypes and included heterozygous calls. Without understanding ploidy, genotype representation, joint calling, coverage, and filtering, it would be easy to apply a technically valid AI-generated workflow to the wrong biological situation.

The main value of AI is that it can accelerate pipeline development, explain commands, and provide a useful starting structure, but biological and computational knowledge is still necessary to determine whether the assumptions and thresholds are appropriate. The labs taught me how to ask questions such as whether coverage is sufficient, whether the correct depth field is being filtered, whether a stronger filter removes more false positives than true variants, and whether an apparent SNP is actually supported by the underlying reads. Without understanding these concepts, I could determine whether a command executes, but I could not determine whether the resulting VCF is biologically or statistically trustworthy. For that reason, I think AI is most useful after learning the fundamentals: it can make the analysis faster, but understanding the task is what allows the user to recognize incorrect assumptions and validate the results.