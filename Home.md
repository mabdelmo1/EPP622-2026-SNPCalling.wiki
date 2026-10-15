# EPP622 Test 2 — SNP Calling Lab Notebook

Your Name: Mai Abdelmotaleb

Server: UTK ISAAC cluster

Repository URL: [https://github.com/mabdelmo1/EPP622-2026-SNPCalling.git](https://github.com/mabdelmo1/EPP622-2026-SNPCalling.git)

## Setup

Create directory and symbolically link provided files.

I created a separate Test 2 working directory with subdirectories for the raw reads, reference genome, evaluation files, and analysis outputs.

```bash
# Create the Test 2 working directory and the subdirectories used throughout the analysis.
cd /lustre/isaac24/proj/UTK0505/mabdelmo
mkdir -p test2
cd test2
mkdir -p raw_data ref check analyses
```

I created symbolic links to the provided FASTQ files so that I could work with the original sequencing data without copying or modifying the instructor-provided files.

```bash
# Link the provided paired-end FASTQ files into my project directory.
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*.fastq.gz raw_data/
```

I also linked the provided reference genome and its associated index files.

```bash
# Link the provided sacCer3 reference genome and index files.
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/* ref/
```

Finally, I linked the provided SNP truth set and evaluation script so that I could compare my SNP calls with the known simulated variants later in the analysis.

```bash
# Link the truth set and evaluation files provided for Test 2.
ln -s /lustre/isaac24/proj/UTK0505/test2/check/* check/
```

## Step 1: Quality Control (FastQC + MultiQC)

### Commands

I created a directory for the initial FastQC analysis and moved into it.

```bash
# Create the directory for raw-read quality-control results.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2
mkdir -p analyses/01_fastqc
cd analyses/01_fastqc
```

I activated the `snps` Conda environment containing the bioinformatics programs used for this analysis.

```bash
# Activate the Conda environment containing the SNP-calling software.
conda activate snps
```

I checked that FastQC and MultiQC were available in the active environment.

```bash
# Confirm that FastQC and MultiQC are available.
which fastqc
which multiqc
```

I ran FastQC on all eight raw paired-end FASTQ files to examine read quality, adapter contamination, sequence quality, and other possible problems.

```bash
# Run FastQC on all raw R1 and R2 FASTQ files using two threads.
fastqc -t 2 ../../raw_data/*.fastq.gz -o .
```

I then used MultiQC to combine the individual FastQC reports so that I could compare the samples in one report.

```bash
# Combine all raw-read FastQC reports into a single MultiQC report.
multiqc .
```

MultiQC reports read counts in a rounded form and does not directly give the total number of bases for each FASTQ file. I therefore calculated the exact number of reads, total bases, and mean read length for each file.

```bash
# Count reads and bases and calculate mean read length for every raw FASTQ file.
for f in ../../raw_data/*.fastq.gz; do
  echo -ne "$(basename "$f")\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This command reports the filename, total number of reads, total number of bases, and mean read length for each FASTQ file.

### Results

MultiQC report path and name:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/01_fastqc/multiqc_report.html`

For each biological sample, I added the R1 and R2 values together.

| **Sample** | **Total reads** | **Total bases** | **Quality issues?** |
| ---------- | --------------- | --------------- | ------------------- |
| A | 1,609,300 | 241,395,000 | Problem free |
| B | 321,860 | 48,279,000 | Low coverage |
| C | 1,609,300 | 241,395,000 | Adapter and poly-G issues |
| D | 1,609,300 | 241,395,000 | Low read quality |

Sample A had the same general read quantity as Samples C and D and did not show the major QC problems seen in the other samples, so I treated it as the problem-free sample.

Sample B had only 321,860 total reads across R1 and R2, corresponding to 160,930 read pairs. Samples A, C, and D each had 1,609,300 total reads, so Sample B had about one-fifth as much sequencing data. I therefore expected it to have much lower sequencing depth later in the analysis.

Sample C showed adapter contamination in the FastQC results and corresponded to the adapter/poly-G problem in the simulated dataset.

Sample D showed poor per-base sequence quality in both R1 and R2. Its read count was similar to Samples A and C, so the main issue was read quality rather than sequencing quantity.

## Step 2: Read Trimming and Filtering (fastp)

The raw QC results showed that Sample C had adapter/poly-G contamination. I used fastp to trim the paired-end reads. Because poly-G trimming was needed for these simulated reads, I used `-g` to force poly-G trimming. I also used `--detect_adapter_for_pe` so that fastp would detect adapter sequences using information from the paired-end reads.

### Commands

I created a directory for the fastp results and activated the same Conda environment.

```bash
# Move to the Test 2 project directory and create the fastp analysis directory.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2
mkdir -p analyses/02_fastp
cd analyses/02_fastp

# Activate the Conda environment containing fastp, FastQC, and MultiQC.
conda activate snps

# Confirm that fastp is available.
which fastp
```

I ran fastp separately for each paired-end sample. The `-g` option forces poly-G trimming, while `--detect_adapter_for_pe` enables paired-end adapter detection.

```bash
# Trim Sample A, including forced poly-G trimming and paired-end adapter detection.
fastp \
  -i ../../raw_data/Sample_A_R1.fastq.gz \
  -I ../../raw_data/Sample_A_R2.fastq.gz \
  -o Sample_A_R1.trimmed.fastq.gz \
  -O Sample_A_R2.trimmed.fastq.gz \
  -g \
  --detect_adapter_for_pe \
  -h Sample_A_fastp.html \
  -j Sample_A_fastp.json \
  -w 2
```

```bash
# Trim Sample B, including forced poly-G trimming and paired-end adapter detection.
fastp \
  -i ../../raw_data/Sample_B_R1.fastq.gz \
  -I ../../raw_data/Sample_B_R2.fastq.gz \
  -o Sample_B_R1.trimmed.fastq.gz \
  -O Sample_B_R2.trimmed.fastq.gz \
  -g \
  --detect_adapter_for_pe \
  -h Sample_B_fastp.html \
  -j Sample_B_fastp.json \
  -w 2
```

```bash
# Trim Sample C, including forced poly-G trimming and paired-end adapter detection.
fastp \
  -i ../../raw_data/Sample_C_R1.fastq.gz \
  -I ../../raw_data/Sample_C_R2.fastq.gz \
  -o Sample_C_R1.trimmed.fastq.gz \
  -O Sample_C_R2.trimmed.fastq.gz \
  -g \
  --detect_adapter_for_pe \
  -h Sample_C_fastp.html \
  -j Sample_C_fastp.json \
  -w 2
```

```bash
# Trim Sample D, including forced poly-G trimming and paired-end adapter detection.
fastp \
  -i ../../raw_data/Sample_D_R1.fastq.gz \
  -I ../../raw_data/Sample_D_R2.fastq.gz \
  -o Sample_D_R1.trimmed.fastq.gz \
  -O Sample_D_R2.trimmed.fastq.gz \
  -g \
  --detect_adapter_for_pe \
  -h Sample_D_fastp.html \
  -j Sample_D_fastp.json \
  -w 2
```

I checked that all of the trimmed FASTQ files were created.

```bash
# Confirm that the trimmed paired-end FASTQ files were created.
ls -lh *.trimmed.fastq.gz
```

I then ran FastQC again on the trimmed reads to check the results of trimming.

```bash
# Remove the previous post-trim QC directory and create a clean one for the corrected run.
rm -rf fastqc_trimmed
mkdir fastqc_trimmed

# Run FastQC on all corrected trimmed FASTQ files.
fastqc -t 2 *.trimmed.fastq.gz -o fastqc_trimmed
```

I combined the post-trimming FastQC reports with MultiQC and gave the report a specific name so that it was easy to distinguish from the raw-read report.

```bash
# Move into the post-trimming FastQC directory.
cd fastqc_trimmed

# Combine the eight trimmed-read FastQC reports into one MultiQC report.
multiqc -f -n posttrim_multiqc.html .
```

I then calculated the exact read count, total number of bases, and mean read length for each corrected trimmed FASTQ file.

```bash
# Count reads and bases and calculate mean read length after trimming.
for f in ../*.trimmed.fastq.gz; do
  echo -ne "$(basename "$f")\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

The corrected output was:

```text
Sample_A_R1.trimmed.fastq.gz  804650  120685966  150.0
Sample_A_R2.trimmed.fastq.gz  804650  120685945  150.0
Sample_B_R1.trimmed.fastq.gz  160930   24138101  150.0
Sample_B_R2.trimmed.fastq.gz  160930   24138092  150.0
Sample_C_R1.trimmed.fastq.gz  788629   99262858  125.9
Sample_C_R2.trimmed.fastq.gz  788629   99240549  125.8
Sample_D_R1.trimmed.fastq.gz  804650  120667096  150.0
Sample_D_R2.trimmed.fastq.gz  804650  120667024  150.0
```

I calculated the reference genome size using the FASTA index so that I could estimate theoretical sequencing coverage after trimming.

```bash
# Calculate the total reference genome size from the FASTA index.
awk '{sum += $2} END {print sum}' \
  /lustre/isaac24/proj/UTK0505/mabdelmo/test2/ref/sacCer3.fa.fai
```

The reference genome size was:

```text
12071326
```

Therefore, the reference genome size used for the coverage calculations was **12,071,326 bp**.

I calculated approximate theoretical sequencing coverage using:

`coverage = total trimmed bases / reference genome size`

### Results

Post-trimming MultiQC report path and name:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/02_fastp/fastqc_trimmed/posttrim_multiqc.html`

For each biological sample, I combined the R1 and R2 read counts and base counts.

| **Sample** | **Reads before** | **Reads after** | **Mean length before** | **Mean length after** | **Coverage after trimming** |
| ---------- | ---------------- | --------------- | ---------------------- | --------------------- | --------------------------- |
| A | 1,609,300 | 1,609,300 | 150.0 | 150.0 | 20.00× |
| B | 321,860 | 321,860 | 150.0 | 150.0 | 4.00× |
| C | 1,609,300 | 1,577,258 | 150.0 | 125.9 | 16.44× |
| D | 1,609,300 | 1,609,300 | 150.0 | 150.0 | 19.99× |

Sample A changed very little after trimming. All 1,609,300 reads were retained and its theoretical sequencing coverage remained approximately 20.00×.

Sample B also changed very little during trimming. All 321,860 reads were retained, but its theoretical coverage was only about 4.00× because it started with far fewer reads than the other samples. This supports low sequencing quantity as the main problem for Sample B.

Sample C was affected much more strongly by trimming. fastp detected Illumina TruSeq adapter sequences in both R1 and R2. In total, 620,802 reads had adapter sequence trimmed, and 32,042 reads were removed as adapter dimers. After trimming, Sample C had 1,577,258 reads instead of 1,609,300, and its mean read length decreased from 150 bp to approximately 125.9 bp. Its theoretical coverage also decreased to approximately 16.44×. These results show that Sample C contained substantial adapter contamination and that paired-end adapter detection removed a large amount of non-biological sequence.

Sample D retained essentially all of its sequence, with 1,609,300 reads after trimming and approximately 19.99× theoretical coverage. fastp did not remove reads for low quality, so the poor-quality bases identified during the initial FastQC step were largely still present for alignment. This means trimming did not correct Sample D's main problem, which was low base quality rather than adapter contamination or low read count.

## Step 2: Read Trimming and Filtering (fastp)

The raw FastQC results showed that Sample C had adapter contamination and was the sample with the adapter/poly-G problem. I used `fastp` to clean the paired-end reads before alignment. I kept `-g` to force poly-G trimming and added `--detect_adapter_for_pe` so that fastp would detect paired-end adapter sequence directly.

### Commands

```bash
# Move to the Test 2 project directory and create the fastp output directory.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2
mkdir -p analyses/02_fastp
cd analyses/02_fastp

# Activate the Conda environment containing fastp, FastQC, and MultiQC.
conda activate snps

# Confirm that fastp is available.
which fastp
```

I ran fastp separately for each sample.

```bash
# Trim Sample A.
fastp \
  -i ../../raw_data/Sample_A_R1.fastq.gz \
  -I ../../raw_data/Sample_A_R2.fastq.gz \
  -o Sample_A_R1.trimmed.fastq.gz \
  -O Sample_A_R2.trimmed.fastq.gz \
  -g \
  --detect_adapter_for_pe \
  -h Sample_A_fastp.html \
  -j Sample_A_fastp.json \
  -w 2
```

```bash
# Trim Sample B.
fastp \
  -i ../../raw_data/Sample_B_R1.fastq.gz \
  -I ../../raw_data/Sample_B_R2.fastq.gz \
  -o Sample_B_R1.trimmed.fastq.gz \
  -O Sample_B_R2.trimmed.fastq.gz \
  -g \
  --detect_adapter_for_pe \
  -h Sample_B_fastp.html \
  -j Sample_B_fastp.json \
  -w 2
```

```bash
# Trim Sample C.
fastp \
  -i ../../raw_data/Sample_C_R1.fastq.gz \
  -I ../../raw_data/Sample_C_R2.fastq.gz \
  -o Sample_C_R1.trimmed.fastq.gz \
  -O Sample_C_R2.trimmed.fastq.gz \
  -g \
  --detect_adapter_for_pe \
  -h Sample_C_fastp.html \
  -j Sample_C_fastp.json \
  -w 2
```

```bash
# Trim Sample D.
fastp \
  -i ../../raw_data/Sample_D_R1.fastq.gz \
  -I ../../raw_data/Sample_D_R2.fastq.gz \
  -o Sample_D_R1.trimmed.fastq.gz \
  -O Sample_D_R2.trimmed.fastq.gz \
  -g \
  --detect_adapter_for_pe \
  -h Sample_D_fastp.html \
  -j Sample_D_fastp.json \
  -w 2
```

I checked that the trimmed FASTQ files were created.

```bash
# Confirm that all trimmed FASTQ files are present.
ls -lh *.trimmed.fastq.gz
```

I then ran FastQC again on the trimmed reads.

```bash
# Create a clean directory for post-trimming FastQC results.
rm -rf fastqc_trimmed
mkdir fastqc_trimmed

# Run FastQC on all trimmed reads.
fastqc -t 2 *.trimmed.fastq.gz -o fastqc_trimmed
```

I combined the post-trimming FastQC reports with MultiQC.

```bash
# Move into the post-trimming FastQC directory.
cd fastqc_trimmed

# Combine the eight FastQC reports into one MultiQC report.
multiqc -f -n posttrim_multiqc.html .
```

I also counted the reads and bases again after trimming and calculated the mean read length for each file.

```bash
# Count reads and bases and calculate mean read length after trimming.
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
Sample_C_R1.trimmed.fastq.gz  788629   99262858  125.9
Sample_C_R2.trimmed.fastq.gz  788629   99240549  125.8
Sample_D_R1.trimmed.fastq.gz  804650  120667096  150.0
Sample_D_R2.trimmed.fastq.gz  804650  120667024  150.0
```

To estimate theoretical sequencing coverage after trimming, I first calculated the size of the reference genome from the FASTA index.

```bash
# Calculate the total reference genome size.
awk '{sum += $2} END {print sum}' \
  /lustre/isaac24/proj/UTK0505/mabdelmo/test2/ref/sacCer3.fa.fai
```

The reference genome size was:

```text
12071326
```

I used:

`coverage = total trimmed bases / reference genome size`

### Results

Post-trimming MultiQC report:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/02_fastp/fastqc_trimmed/posttrim_multiqc.html`

| **Sample** | **Reads before** | **Reads after** | **Mean length before** | **Mean length after** | **Coverage after trimming** |
| ---------- | ---------------- | --------------- | ---------------------- | --------------------- | --------------------------- |
| A | 1,609,300 | 1,609,300 | 150.0 | 150.0 | 20.00× |
| B | 321,860 | 321,860 | 150.0 | 150.0 | 4.00× |
| C | 1,609,300 | 1,577,258 | 150.0 | 125.9 | 16.44× |
| D | 1,609,300 | 1,609,300 | 150.0 | 150.0 | 19.99× |

Sample A changed very little after trimming. The read count stayed the same and the estimated coverage remained about 20×.

Sample B also changed very little during trimming. It kept all of its reads, but because it started with far fewer reads than the other samples, its estimated coverage remained only about 4×.

Sample C was the sample most affected by trimming. fastp detected Illumina TruSeq adapters in both R1 and R2. A total of 620,802 reads had adapter sequence trimmed, and 32,042 reads were removed as adapter dimers. After trimming, the total read count decreased to 1,577,258 and the mean read length dropped to about 125.9 bp. The estimated coverage also decreased to about 16.44×. This was consistent with the adapter contamination seen in the raw QC.

Sample D kept essentially all of its reads and remained close to 20× theoretical coverage. fastp did not remove reads because of low quality, so the main issue identified for Sample D was still present after trimming. In other words, trimming did not really solve the poor base-quality problem for this sample.

## Step 3: Alignment (bwa-mem2 + samtools)

After trimming, I aligned each sample to the `sacCer3` reference genome using BWA-MEM2. The alignments were piped directly into `samtools sort` so that the output BAM files were already coordinate sorted. I then indexed the BAM files and calculated several alignment statistics.

### Commands

```bash
# Move to the Test 2 project directory and create the alignment output directory.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2
mkdir -p analyses/03_alignment
cd analyses/03_alignment

# Activate the Conda environment containing bwa-mem2, samtools, and MultiQC.
conda activate snps

# Confirm that bwa-mem2 and samtools are available.
which bwa-mem2
which samtools
```

I aligned Sample A to the reference genome. I included a read group with the sample ID, sample name, and sequencing platform so that the sample would be identified correctly during variant calling.

```bash
# Align Sample A and create a coordinate-sorted BAM file.
bwa-mem2 mem \
  -t 2 \
  -R '@RG\tID:Sample_A\tSM:Sample_A\tPL:ILLUMINA' \
  ../../ref/sacCer3.fa \
  ../02_fastp/Sample_A_R1.trimmed.fastq.gz \
  ../02_fastp/Sample_A_R2.trimmed.fastq.gz \
| samtools sort -@ 2 -o Sample_A.sorted.bam

# Index the Sample A BAM file.
samtools index Sample_A.sorted.bam
```

I repeated the same alignment procedure for Sample B.

```bash
# Align Sample B and create a coordinate-sorted BAM file.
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
# Align Sample C and create a coordinate-sorted BAM file.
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
# Align Sample D and create a coordinate-sorted BAM file.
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

I checked that the BAM files and their index files were created.

```bash
# Confirm that all BAM and BAM index files are present.
ls -lh *.bam *.bai
```

I used `samtools flagstat` to summarize mapping and pairing for each sample.

```bash
# Generate flagstat reports for all four samples.
samtools flagstat Sample_A.sorted.bam > Sample_A.flagstat.txt
samtools flagstat Sample_B.sorted.bam > Sample_B.flagstat.txt
samtools flagstat Sample_C.sorted.bam > Sample_C.flagstat.txt
samtools flagstat Sample_D.sorted.bam > Sample_D.flagstat.txt
```

I also generated `samtools stats` reports for each BAM file.

```bash
# Generate detailed samtools statistics for all four samples.
samtools stats Sample_A.sorted.bam > Sample_A.stats.txt
samtools stats Sample_B.sorted.bam > Sample_B.stats.txt
samtools stats Sample_C.sorted.bam > Sample_C.stats.txt
samtools stats Sample_D.sorted.bam > Sample_D.stats.txt
```

I generated `samtools coverage` reports as an additional summary of chromosome-level coverage and mean depth.

```bash
# Generate coverage reports for each sample.
for s in A B C D; do
  samtools coverage Sample_${s}.sorted.bam > Sample_${s}.coverage.txt
done
```

I calculated the mean aligned depth across the complete reference genome using `samtools depth -a`.

```bash
# Calculate mean aligned depth across the reference for each sample.
for s in A B C D; do
  echo -n "Sample_${s} "
  samtools depth -a Sample_${s}.sorted.bam \
    | awk '{sum += $3; n++} END {printf "%.2f\n", sum/n}'
done
```

The output was:

```text
Sample_A 20.00
Sample_B 4.00
Sample_C 16.44
Sample_D 19.13
```

I extracted the mapped and properly paired percentages from the flagstat reports.

```bash
# Display mapped and properly paired percentages for each sample.
for s in A B C D; do
  echo "===== Sample_${s} ====="
  samtools flagstat Sample_${s}.sorted.bam \
    | grep -E "mapped \(|properly paired"
done
```

The relevant output was:

```text
===== Sample_A =====
1609300 + 0 mapped (100.00% : N/A)
1609300 + 0 properly paired (100.00% : N/A)

===== Sample_B =====
321860 + 0 mapped (100.00% : N/A)
321860 + 0 properly paired (100.00% : N/A)

===== Sample_C =====
1577258 + 0 mapped (100.00% : N/A)
1577256 + 0 properly paired (100.00% : N/A)

===== Sample_D =====
1609301 + 0 mapped (100.00% : N/A)
1609296 + 0 properly paired (100.00% : N/A)
```

Finally, I combined the `samtools stats`, `flagstat`, and `coverage` reports using MultiQC.

```bash
# Build the alignment MultiQC report using samtools stats, flagstat, and coverage outputs.
multiqc -f -n alignment_multiqc.html .
```

### Results

Alignment MultiQC report path and name:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/03_alignment/alignment_multiqc.html`

| **Sample** | **% mapped** | **% properly paired** | **Mean aligned depth** |
| ---------- | ------------ | --------------------- | ---------------------- |
| A | 100.00% | 100.00% | 20.00× |
| B | 100.00% | 100.00% | 4.00× |
| C | 100.00% | 100.00% | 16.44× |
| D | 100.00% | 100.00% | 19.13× |

Sample A had 100% mapped and properly paired reads and an average depth of approximately 20×. This was the expected result for the problem-free sample.

Sample B also had 100% mapping, but its mean aligned depth was only 4×. This shows that its main problem was not alignment. The reads that were present mapped successfully, but there were simply far fewer reads available.

Sample C had essentially complete mapping after the corrected adapter-trimming step. Its mean aligned depth was 16.44×, which was lower than Sample A because a substantial amount of adapter-contaminated sequence had been removed during fastp trimming. The remaining reads aligned well to the reference.

Sample D also mapped well, with approximately 100% mapped and properly paired reads and a mean aligned depth of 19.13×. The high mapping rate does not mean that the base-quality problem disappeared. The reads could still be placed correctly on the reference even though many individual base calls had low quality.

These results show why mapping percentage and sequencing depth need to be considered separately. Sample B had 100% mapping but only about 4× depth, while Sample D had high mapping and nearly 20× depth but still had poor base quality. Both situations can affect SNP calling, but for different reasons.

## Step 4: Variant Calling (bcftools mpileup + call)

After alignment, I used `bcftools mpileup` and `bcftools call` to identify SNPs jointly across all four samples. The BAM files were analyzed together so that the same variant sites could be compared across Samples A–D.

### Commands

```bash
# Move to the bcftools analysis directory.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools

# Activate the Conda environment containing bcftools.
conda activate snps
```

I created a text file listing the four BAM files that would be used for joint variant calling.

```bash
# Create a list of the four BAM files for joint variant calling.
ls ../03_alignment/*.bam > bam_list.txt
```

I then ran `bcftools mpileup` using the `sacCer3` reference genome. I used a minimum mapping quality of 5 with `-q 5` and requested several depth and strand-related annotations that would be useful later when examining individual SNP calls.

The uncompressed BCF output from `mpileup` was piped directly into `bcftools call`.

```bash
# Generate genotype likelihoods from the aligned reads and call variants jointly across all four samples.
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

Because no explicit ploidy option was provided, bcftools treated the samples as diploid. This matched the truth set used for this exercise, which contains genotypes such as `0/0`, `0/1`, and `1/1`.

I indexed the raw VCF so that it could be queried by genomic position.

```bash
# Index the raw VCF file.
bcftools index -f test2.raw.vcf.gz
```

I also generated summary statistics for the raw variant calls.

```bash
# Generate summary statistics for the raw VCF.
bcftools stats test2.raw.vcf.gz > test2.raw.stats.txt
```

I checked the main summary fields from the stats report.

```bash
# Display the main summary statistics from the raw VCF.
grep '^SN' test2.raw.stats.txt
```

### Results

Raw VCF:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.raw.vcf.gz`

Raw statistics report:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.raw.stats.txt`

The raw joint call contained:

| **Metric** | **Value** |
| ---------- | --------- |
| Number of samples | 4 |
| Number of records | 4,920 |
| Number of SNPs | 4,920 |
| Number of indels | 0 |
| Number of multiallelic sites | 0 |

All 4,920 raw variant records were SNPs. No indels or multiallelic sites were reported.

The main annotations requested from `bcftools mpileup` were:

- `AD` — allele depth for the reference and alternate alleles
- `ADF` — allele depth on the forward strand
- `ADR` — allele depth on the reverse strand
- `DP` — read depth
- `SP` — strand-bias statistic

These fields were useful later when looking more closely at false-positive and false-negative SNP calls.

One detail that became important later was the difference between site-level and sample-level depth. `INFO/DP` describes depth at the variant site across the joint call, while `FORMAT/DP` describes the depth for an individual sample. This matters because a site can have reasonable total depth across all four samples even when one sample has very little evidence for its own genotype.

## Step 5: Filtering (bcftools filter)

I applied two hard-filtering strategies to the raw SNP calls so that I could compare a relatively gentle filter with a more stringent one.

The gentle filter removed variants with either:

- `QUAL < 20`
- `INFO/DP < 5`

The stringent filter removed variants with any of the following:

- `QUAL < 30`
- `INFO/DP < 10`
- `INFO/MQ < 40`

Here, `QUAL` represents confidence in the variant call, `INFO/DP` is the total site-level depth across the joint call, and `INFO/MQ` is the mapping-quality annotation for the site.

Because I used the `-e` option, variants were excluded when they matched the filter expression. The `||` operator means that a site was removed if any one of the listed conditions was true.

### Commands

```bash
# Move to the bcftools analysis directory.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools

# Activate the Conda environment containing bcftools.
conda activate snps
```

I first applied the gentle filter.

```bash
# Remove variants with low QUAL or low site-level depth.
bcftools filter \
  -e 'QUAL<20 || INFO/DP<5' \
  -Oz \
  -o test2.gentle.vcf.gz \
  test2.raw.vcf.gz
```

I indexed the gentle-filtered VCF.

```bash
# Index the gentle-filtered VCF.
bcftools index -f test2.gentle.vcf.gz
```

I then applied the more stringent filter.

```bash
# Remove variants with low QUAL, low site-level depth, or low mapping quality.
bcftools filter \
  -e 'QUAL<30 || INFO/DP<10 || INFO/MQ<40' \
  -Oz \
  -o test2.stringent.vcf.gz \
  test2.raw.vcf.gz
```

I indexed the stringent-filtered VCF.

```bash
# Index the stringent-filtered VCF.
bcftools index -f test2.stringent.vcf.gz
```

I generated summary statistics for both filtered VCF files.

```bash
# Generate statistics for the gentle-filtered VCF.
bcftools stats test2.gentle.vcf.gz > test2.gentle.stats.txt

# Generate statistics for the stringent-filtered VCF.
bcftools stats test2.stringent.vcf.gz > test2.stringent.stats.txt
```

I checked the main summary fields from both reports.

```bash
# Display the main statistics for the gentle-filtered VCF.
grep '^SN' test2.gentle.stats.txt

# Display the main statistics for the stringent-filtered VCF.
grep '^SN' test2.stringent.stats.txt
```

### Results

Gentle-filter statistics report:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.gentle.stats.txt`

Stringent-filter statistics report:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools/test2.stringent.stats.txt`

| **VCF** | **SNP records** | **Indels** | **Multiallelic sites** |
| ------- | --------------- | ---------- | ---------------------- |
| Raw | 4,920 | 0 | 0 |
| Gentle | 4,869 | 0 | 0 |
| Stringent | 4,774 | 0 | 0 |

The gentle filter reduced the number of SNP records from 4,920 to 4,869, so 51 raw SNP records did not meet the gentle thresholds.

The stringent filter reduced the number further to 4,774 SNP records, removing 146 records relative to the raw VCF.

At this stage, I could only see that the more stringent filter removed more sites. Whether those removed sites were mostly false positives or true SNPs could not be determined from the record counts alone, so I evaluated all three VCFs against the provided truth set in the next step.

## Step 6: Evaluate SNP Calls Against the Truth Set

I evaluated the raw, gentle-filtered, and stringent-filtered SNP calls against the provided truth set using the supplied `evaluate_snps_v4.py` script.

The truth set contained 5,000 SNPs per sample, including 2,954 heterozygous SNPs and 2,046 homozygous-alt SNPs.

### Commands

```bash
# Move to the bcftools directory, where the VCF files are located.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/04_bcftools

# Activate the Conda environment.
conda activate snps

# Create the evaluation output directory if it does not already exist.
mkdir -p ../05_evaluation
```

I first evaluated the raw SNP calls.

```bash
# Compare the raw SNP calls with the provided truth set for all four samples.
python3 ../../check/evaluate_snps_v4.py \
  --truth ../../check/truth_snps.vcf \
  --calls test2.raw.vcf.gz \
  --all-samples \
  --tag raw \
  --outdir ../05_evaluation
```

I then evaluated the gentle-filtered SNP calls.

```bash
# Compare the gentle-filtered SNP calls with the truth set.
python3 ../../check/evaluate_snps_v4.py \
  --truth ../../check/truth_snps.vcf \
  --calls test2.gentle.vcf.gz \
  --all-samples \
  --tag gentle \
  --outdir ../05_evaluation
```

Finally, I evaluated the stringent-filtered SNP calls.

```bash
# Compare the stringent-filtered SNP calls with the truth set.
# I used the tag "strict" for the output files.
python3 ../../check/evaluate_snps_v4.py \
  --truth ../../check/truth_snps.vcf \
  --calls test2.stringent.vcf.gz \
  --all-samples \
  --tag strict \
  --outdir ../05_evaluation
```

The stringent-filtered VCF was evaluated with the tag `strict`, so the corresponding output files contain `strict` in their filenames.

The evaluator produced a summary file along with separate false-positive, false-negative, and genotype-confusion tables for each sample and filtering level.

Summary file:

`/lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses/05_evaluation/summary_all_runs.tsv`

### Evaluation metrics

The evaluator reports several statistics:

- **True positive (TP):** a SNP that is present in the truth set and was correctly detected.
- **False positive (FP):** a SNP that was called but is not present in the truth set.
- **False negative (FN):** a true SNP that was missed.
- **Precision:** the fraction of called SNPs that are correct. Higher precision means fewer false positives.
- **Recall:** the fraction of true SNPs that were successfully detected. Higher recall means fewer false negatives.
- **F1 score:** a combined measure of precision and recall.
- **Recall (het):** recall calculated specifically for heterozygous SNPs.
- **Recall (hom):** recall calculated specifically for homozygous-alt SNPs.
- **Genotype concordance:** the fraction of detected truth SNPs that were assigned the correct genotype.
- **Reference dropout:** a true heterozygous SNP was detected but called as `1/1`.
- **Allelic dropout:** a true heterozygous SNP was not detected.

## Directory structure

From the main analyses directory, I used `tree` to record the final organization of the analysis files.

```bash
# Move to the main analyses directory and print the final directory structure.
cd /lustre/isaac24/proj/UTK0505/mabdelmo/test2/analyses
tree .
```

The final directory structure was:

```text
.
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
│   └── Sample_D_R2_fastqc.zip
├── 02_fastp
│   ├── fastqc_trimmed
│   │   ├── posttrim_multiqc_data
│   │   │   ├── fastqc_adapter_content_plot.txt
│   │   │   ├── fastqc_per_base_n_content_plot.txt
│   │   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   │   ├── fastqc_sequence_counts_plot.txt
│   │   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   │   ├── fastqc_sequence_length_distribution_plot.txt
│   │   │   ├── fastqc-status-check-heatmap.txt
│   │   │   ├── llms-full.txt
│   │   │   ├── multiqc_citations.txt
│   │   │   ├── multiqc_data.json
│   │   │   ├── multiqc_fastqc.txt
│   │   │   ├── multiqc_general_stats.txt
│   │   │   ├── multiqc.log
│   │   │   ├── multiqc.parquet
│   │   │   ├── multiqc_software_versions.txt
│   │   │   └── multiqc_sources.txt
│   │   ├── posttrim_multiqc.html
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
│   ├── alignment_multiqc_data
│   │   ├── llms-full.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_samtools_coverage.txt
│   │   ├── multiqc_samtools_flagstat.txt
│   │   ├── multiqc_samtools_stats.txt
│   │   ├── multiqc_software_versions.txt
│   │   ├── multiqc_sources.txt
│   │   ├── samtools_alignment_plot.txt
│   │   ├── samtools-coverage_Bases.txt
│   │   ├── samtools-coverage_BQ.txt
│   │   ├── samtools-coverage_Coverage.txt
│   │   ├── samtools-coverage_Mean_depth.txt
│   │   ├── samtools-coverage_MQ.txt
│   │   ├── samtools-coverage_Reads.txt
│   │   ├── samtools-coverage-table.txt
│   │   ├── samtools-flagstat-pct-table.txt
│   │   ├── samtools-flagstat-table.txt
│   │   ├── samtools_insert_size.txt
│   │   └── samtools-stats-dp.txt
│   ├── alignment_multiqc.html
│   ├── Sample_A.coverage.txt
│   ├── Sample_A.flagstat.txt
│   ├── Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai
│   ├── Sample_A.stats.txt
│   ├── Sample_B.coverage.txt
│   ├── Sample_B.flagstat.txt
│   ├── Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai
│   ├── Sample_B.stats.txt
│   ├── Sample_C.coverage.txt
│   ├── Sample_C.flagstat.txt
│   ├── Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai
│   ├── Sample_C.stats.txt
│   ├── Sample_D.coverage.txt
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

9 directories, 180 files
```

### Results

| **Sample** | **Filter** | **TP** | **FP** | **FN** | **Precision** | **Recall** | **F1** |
| ---------- | ---------- | -----: | -----: | -----: | ------------: | ---------: | -----: |
| A | raw | 4,875 | 0 | 125 | 1.0000 | 0.9750 | 0.9873 |
| A | gentle | 4,864 | 0 | 136 | 1.0000 | 0.9728 | 0.9862 |
| A | strict | 4,772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| B | raw | 4,422 | 23 | 578 | 0.9948 | 0.8844 | 0.9364 |
| B | gentle | 4,419 | 0 | 581 | 1.0000 | 0.8838 | 0.9383 |
| B | strict | 4,347 | 0 | 653 | 1.0000 | 0.8694 | 0.9301 |
| C | raw | 4,871 | 2 | 129 | 0.9996 | 0.9742 | 0.9867 |
| C | gentle | 4,865 | 0 | 135 | 1.0000 | 0.9730 | 0.9863 |
| C | strict | 4,772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| D | raw | 4,859 | 15 | 141 | 0.9969 | 0.9718 | 0.9842 |
| D | gentle | 4,851 | 1 | 149 | 0.9998 | 0.9702 | 0.9848 |
| D | strict | 4,761 | 0 | 239 | 1.0000 | 0.9522 | 0.9755 |

Sample A already performed very well in the raw call set. It had no false positives and 125 false negatives. Since precision was already 1.0, filtering mainly increased the number of missed SNPs.

Sample B performed the worst overall. The raw calls had 23 false positives and 578 false negatives. Gentle filtering removed all 23 false positives while increasing the false-negative count only slightly to 581. The F1 score increased from 0.9364 to 0.9383. Under the stringent filter, recall dropped further and the number of false negatives increased to 653.

Sample C performed similarly to Sample A. The raw calls had only two false positives and 129 false negatives. Gentle filtering removed both false positives while increasing the false-negative count to 135. The stringent filter increased the number of false negatives to 228.

Sample D had 15 false positives and 141 false negatives in the raw calls. Gentle filtering reduced the false positives to one, while the number of false negatives increased to 149. Its F1 score increased slightly from 0.9842 to 0.9848. The stringent filter removed all false positives but increased the false-negative count to 239.

Overall, the gentle filter gave the best balance for Samples B and D because it removed most or all false positives without a large loss in recall. The stringent filter gave perfect precision for every sample, but it also removed more true SNPs.

### Heterozygous and homozygous-alt recall

| **Sample** | **Filter** | **Recall (het)** | **Recall (hom-alt)** |
| ---------- | ---------- | ---------------: | -------------------: |
| A | raw | 0.9739 | 0.9765 |
| A | gentle | 0.9712 | 0.9751 |
| A | strict | 0.9516 | 0.9585 |
| B | raw | 0.8375 | 0.9521 |
| B | gentle | 0.8365 | 0.9521 |
| B | strict | 0.8216 | 0.9384 |
| C | raw | 0.9729 | 0.9761 |
| C | gentle | 0.9716 | 0.9751 |
| C | strict | 0.9516 | 0.9585 |
| D | raw | 0.9695 | 0.9751 |
| D | gentle | 0.9672 | 0.9746 |
| D | strict | 0.9479 | 0.9585 |

The clearest difference between heterozygous and homozygous-alt recall was in Sample B. Its raw heterozygous recall was 0.8375 compared with 0.9521 for homozygous-alt SNPs. Sample B had only about 4× mean depth, so there were fewer reads available to represent both alleles at heterozygous positions. This made heterozygous SNPs more likely to be missed or incorrectly genotyped.

The higher-depth samples showed much smaller differences between heterozygous and homozygous-alt recall.

### Genotyping results

Sample B also had the largest number of genotype errors. In the raw call set, it had 373 reference-dropout events and 480 allele-dropout events.

This fits with its low sequencing depth. At low depth, a heterozygous site can easily be represented mainly by one allele, which makes both variant detection and correct genotype assignment more difficult.

The other three samples had much higher genotype concordance and far fewer dropout events.

The truth-set evaluation showed that increasing filter stringency was not automatically better. More stringent filtering reduced false positives, but it also removed real SNPs and lowered recall. For this dataset, the gentle filter gave a better balance for the samples that contained false-positive calls.

## Assignment Analysis - Questions

### How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

The samples differed in different ways, which made it useful to separate read quantity from read quality. Samples A, C, and D each started with 1,609,300 total reads across R1 and R2, while Sample B had only 321,860 total reads. This gave Sample B much lower sequencing depth after alignment, about 4× compared with 20.00× for Sample A, 16.44× for Sample C, and 19.13× for Sample D.

Sample B therefore had mainly a coverage problem. Its reads mapped well, but there were not enough of them to provide strong evidence at every SNP position. This was especially important for heterozygous sites, where both alleles need to be sampled. In the raw calls, Sample B had a heterozygous recall of only 0.8375, compared with a homozygous-alt recall of 0.9521.

Sample C had a different problem. It started with a normal number of reads but contained substantial adapter contamination. After proper paired-end adapter trimming, its read count decreased to 1,577,258 and its mean read length dropped to about 125.9 bp. Its aligned depth was therefore lower than Sample A at 16.44×. Even with that loss of sequence, its final SNP-calling performance remained close to Sample A.

Sample D also started with a normal number of reads and had about 19.13× aligned depth, but FastQC showed poor base quality. This is different from low coverage because the reads were present and mapped successfully, but some of the individual nucleotide calls were less reliable. Sample D had 15 false positives in the raw calls even though its mapping percentage and depth were high.

So read count and read quality affect SNP calling in different ways. Low read count mainly reduces coverage and makes it easier to miss variants, especially heterozygous ones. Poor read quality can introduce unreliable base observations even when coverage is high. A sample therefore needs both enough reads and reliable base calls for confident SNP detection and genotyping.

### What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when is it a bad idea? Think specifically about false positives vs false negatives.

Filtering helped remove weak SNP calls, but the results also showed that stronger filtering is not automatically better.

For Sample A, the raw call set already had zero false positives and 125 false negatives. Gentle filtering increased the false negatives to 136, and stringent filtering increased them to 228. Since precision was already 1.0000 before filtering, Sample A gained very little from additional filtering.

Sample B showed a different pattern because of its low coverage. The raw calls contained 23 false positives and 578 false negatives. Gentle filtering removed all 23 false positives while increasing the false negatives only slightly to 581. Its F1 score improved from 0.9364 to 0.9383. The stringent filter was less useful because it increased the false-negative count to 653 and reduced recall to 0.8694. Since Sample B already had limited read support, aggressive filtering removed additional true variants.

Sample C had only two false positives in the raw calls. Gentle filtering removed both of them and increased false negatives from 129 to 135. The stringent filter increased false negatives much more, to 228. This suggests that the adapter problem was handled reasonably well during preprocessing and that aggressive filtering was not necessary.

Sample D benefited somewhat from gentle filtering. Its raw call set contained 15 false positives and 141 false negatives. Gentle filtering reduced the false positives to one while increasing the false negatives to 149, and its F1 score increased slightly from 0.9842 to 0.9848. This makes sense for a sample with poor base quality, because some weak false-positive calls could be removed by moderate quality thresholds. The stringent filter removed the remaining false positive but increased false negatives to 239.

Overall, filtering is useful when it removes many false positives without losing many true variants. It becomes harmful when the thresholds are too strict and true variants are removed faster than false positives are eliminated. In this dataset, the gentle filter gave the best balance for Samples B and D, while the stringent filter improved precision at the cost of noticeably lower recall.

---

### Investigation of Two False Positives and Two False Negatives

I examined two false-positive and two false-negative calls using JBrowse2. I viewed the aligned BAM files together with the raw VCF so that I could compare the genotype calls with the actual read evidence.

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

This false positive was caused by extremely weak sample-specific evidence. JBrowse2 showed that Sample B had only one read at this position, with zero reads supporting the reference A allele and one read supporting the alternate T allele. Although the site had high total depth across the joint call, Sample B's individual `FORMAT/DP` was only one. The variant also had a very low QUAL score of approximately 4.15. Therefore, the heterozygous call for Sample B was effectively based on a single alternate observation, which is not enough evidence to confidently distinguish a true SNP from a sequencing error. The gentle filter removed this site because its QUAL value was below 20. This example also demonstrates the difference between site-level `INFO/DP` and sample-level `FORMAT/DP`: the genomic site had many reads overall, but Sample B's genotype was supported by only one usable read. 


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

This false positive was also caused by weak variant evidence. Although multiple alignments were visible in the surrounding region in JBrowse2, bcftools recorded only one high-quality base in the variant evidence at this position, giving `INFO/DP = 1`. The site also had a very low QUAL score of 3.86 and a mapping-quality value of 27. These values indicate low confidence in the SNP call. This is consistent with Sample D's original poor read-quality problem, although the browser view alone does not prove that poor sequence quality was the sole cause. Both the gentle and stringent filters removed this poorly supported call. 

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

This false negative is a clear example of allelic dropout caused by low sequencing depth. The truth set indicates that Sample B is heterozygous A/G at this position, but JBrowse2 showed only three reads covering the site and all three supported the reference A allele. No reads supporting the alternate G allele were observed, so bcftools called Sample B homozygous reference (`0/0`). The site itself was strongly supported across the other samples and had a high overall QUAL value, showing that this was not a poor SNP globally. Instead, it was a sample-specific genotyping failure caused by insufficient coverage in Sample B. This is consistent with Sample B's mean depth of only about 4× and its lower overall recall.


#### False Negative 2 — Sample D

**Sample:** D  
**Chromosome:** `NC_001133.9`  
**Coordinate:** `160,949`  
**Reference allele:** G  
**Alternate allele:** A  
**Truth genotype:** `0/1`

<img width="662" height="506" alt="FN2" src="https://github.com/user-attachments/assets/afc1e2dd-1e43-410a-b6ca-c864d158b829" />

**Figure caption:** JBrowse2 view of the false-negative G→A SNP in Sample D at `NC_001133.9:160,949`. Nineteen reads cover the position, but all 19 support the reference G allele and none support the true alternate A allele.

This false negative differed from the Sample B example because the site did not have low total read depth. JBrowse2 showed 19 reads covering the position in Sample D, but all 19 supported the reference G allele and none supported the alternate A allele. The immediate cause of the false negative was therefore failure to observe the alternate allele in the aligned reads. Because no A-supporting reads were present, bcftools had no evidence from the observed reads to call the true heterozygous G/A genotype, and the site was absent from the raw SNP VCF. This can be described as allele dropout at the observed-read level, but the browser view alone does not establish why the alternate allele was absent. Sample D had poor overall read quality, which may have contributed to its variant-calling errors, but this individual site does not prove that poor quality was the specific cause. 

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