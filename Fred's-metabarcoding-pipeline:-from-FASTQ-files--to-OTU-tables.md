Welcome! This wiki will present a complete example of metabarcoding pipeline, or at least my version of it.

Please feel free to comment or to contact me to discuss the different steps of the pipeline. Sequencing technologies change rapidly and the metabarcoding community is still far from having established a set of good practices for OTU picking. We should definitively have an open discussion about it.

I intend to keep that page in sync with my own work, and to update it when new software versions or new publications rock the metabarcoding world. For example future `vsearch` improvements (e.g., [the ability to read from pipes](https://github.com/torognes/vsearch/issues/39)) might simplify the pipeline by eliminating the need for temporary files.

# Requirements and dependencies

You will need to install [vsearch](https://github.com/torognes/vsearch), [cutadapt](https://github.com/marcelm/cutadapt/) and [swarm](https://github.com/torognes/swarm).

You will also need `python 2.7` (not tested with python 3) and a recent version of `bash`. MacOS users beware, Apple's Terminal provides an old version of `bash` (version 3). I'll try not to use `bash` version 4 specific code, but I might accidentally do it.

# Environmental study

You will also need metabarcoding data. We are going to work with an Illumina HiSeq dataset of environmental sequences amplified from 29 samples, using the following rRNA 18S primers: FORWARD `5'-CCCTGCCHTTTGTACACAC-3'` and REVERSE `5'-GTAGGTGAACCTGCRGAAGG-3'`. The sequencing company sent us two fastq files: `R1.fq` and `R2.fq`.

# Merge paired-reads

The very first step is to check the [encoding of the fastq files](https://en.wikipedia.org/wiki/FASTQ_format#Encoding) with `vsearch`:
```sh
VSEARCH=$(which vsearch)
FORWARD="R1.fq"
OUTPUT="coolproject.assembled.fastq"

# Check quality encoding (33 or 64?)
"${VSEARCH}" \
    --fastq_chars ${FORWARD} 2> ${OUTPUT/.fastq/.log}
```
```
Reading fastq file 100%  
Read 15466354 sequences.
Qmin 35, QMax 74, Range 40
Guess: -fastq_qmin 2 -fastq_qmax 41 -fastq_ascii 33
Guess: Illumina 1.8+ format (phred+33)
...
```
Now we know how quality is encoded (offset of 33), we can merge paired-reads (R1 and R2). Here is how to do it with `vsearch`:

```sh
VSEARCH=$(which vsearch)
THREADS=4
ENCODING=33
FORWARD="R1.fq.bz2"
OUTPUT="coolproject.assembled.fastq"

# Merge read pairs
"${VSEARCH}" \
    --threads ${THREADS} \
    --fastq_mergepairs ${FORWARD} \
    --reverse ${FORWARD/R1/R2} \
    --fastq_ascii ${ENCODING} \
    --fastqout ${OUTPUT} \
    --fastq_allowmergestagger \
    --quiet 2>> ${OUTPUT/.fastq/.log}
```
The percentage of assembled pairs is appr. 90%. Good.

# Demultiplexing, primer clipping, sample dereplication and quality extraction

Remember that our assembled fastq files contains data from 29 samples. We are going to separate them, an operation known as demultiplexing. In order to do that, we need a file `tags.list` listing our sample names and tag sequences:
```
S04 AGCACTGTAG
S14 CGAGAGATAC
S18 TCTACGTAGC
S20 ACGACTACAG
S21 CGTAGACTAG
S22 TACGAGTATG
S29 ACTGTACAGT
S32 AGTACGCTAT
S34 CACGCTACGT
S35 CAGTAGACGT
S37 TACACACACT
S38 TACACGTGAT
S39 TACAGATCGT
S41 TAGTGTAGAT
S44 TCTAGCGACT
S45 TCTATACTAT
S46 TGACGTATGT
S53 AGTCGAGAGA
S54 AGTGCTACGA
S55 CGATCGTATA
S56 CGCAGTACGA
S59 CGTACTCAGA
S60 CTACGCTCTA
S63 TAGTCGCATA
S68 TCGCTGCGTA
S69 TCTGACGTCA
S70 TGAGTCAGTA
S83 AGTAGTGATC
S86 ATAGATAGAC
```
I chain `cutadapt` commands to select reads containing the tag I am looking for, then I select reads containing the forward primer, and finally reads containing the reverse primer. For each sample, I extract the quality information (after primer clipping), and I produce a dereplicated fasta file (identical sequences are merged).
 
Wow! That script does a lot of things. 
```sh
# Define variables
INPUT="coolproject.assembled.fastq"
TAGS="tags.list"
PRIMER_F="CCCTGCCHTTTGTACACAC"
PRIMER_R="GTAGGTGAACCTGCRGAAGG"
MIN_LENGTH=32
MIN_F=$(( ${#PRIMER_F} * 2 / 3 ))  # primer match should be at least 2/3 of primer length
MIN_R=$(( ${#PRIMER_R} * 2 / 3 ))

# Define binaries, temporary files and output files
CUTADAPT="$(which cutadapt) --discard-untrimmed --minimum-length ${MIN_LENGTH}"
VSEARCH=$(which vsearch)
INPUT_REVCOMP=$(mktemp)
TMP_FASTQ=$(mktemp)
TMP_FASTQ2=$(mktemp)
TMP_FASTA=$(mktemp)
OUTPUT=$(mktemp)
QUALITY_FILE="${INPUT/.fastq/.qual}"
  
# Reverse complement fastq file
"${VSEARCH}" --quiet \
             --fastx_revcomp "${INPUT}" \
             --fastqout "${INPUT_REVCOMP}"

cat "${TAGS}" | awk '{print "S"$2, $1}' | \
    while read TAG_NAME TAG_SEQ ; do
        LOG="${TAG_NAME}.log"
        FINAL_FASTA="${TAG_NAME}.fas"
        
        # Trim tags, forward & reverse primers (search normal and antisens)
        cat "${INPUT}" "${INPUT_REVCOMP}" | \
            ${CUTADAPT} -g "${TAG_SEQ}" -O "${#TAG_SEQ}" - 2> "${LOG}" | \
            ${CUTADAPT} -g "${PRIMER_F}" -O "${MIN_F}" - 2>> "${LOG}" | \
            ${CUTADAPT} -a "${PRIMER_R}" -O "${MIN_F}" - 2>> "${LOG}" > "${TMP_FASTQ}"

        # Discard erroneous sequences and add expected error rates
        "${VSEARCH}" \
            --quiet \
            --fastq_filter "${TMP_FASTQ}" \
            --fastq_maxns 0 \
            --relabel_sha1 \
            --eeout \
            --fastqout "${TMP_FASTQ2}" 2>> "${LOG}"

        # Convert fastq to fasta (discard sequences containing Ns)
        "${VSEARCH}" \
            --quiet \
            --fastq_filter "${TMP_FASTQ}" \
            --fastq_maxns 0 \
            --fastaout "${TMP_FASTA}" 2>> "${LOG}"
        
        # Dereplicate at the study level (vsearch)
        "${VSEARCH}" \
            --quiet \
            --derep_fulllength "${TMP_FASTA}" \
            --sizeout \
            --fasta_width 0 \
            --relabel_sha1 \
            --output "${FINAL_FASTA}" 2>> "${LOG}"

        # Discard quality lines, extract sha1, expected error rates and read length
        sed 'n;n;N;d' "${TMP_FASTQ2}" | \
            awk 'BEGIN {FS = "[;=]"} {if (/^@/) {printf "%s\t%s\t", $1, $3} else {print length($1)}}' | \
            tr -d "@" >> "${OUTPUT}"
    done

# Produce the final quality file
sort -k3,3n -k1,1d -k2,2n "${OUTPUT}" | \
    uniq --check-chars=40 > "${QUALITY_FILE}"

# Clean
rm -f "${INPUT_REVCOMP}" "${TMP_FASTQ}" "${TMP_FASTA}" "${TMP_FASTQ2}" "${OUTPUT}"
```

Please note that I create a reverse-complement version of the fastq file at the beginning of the script. In the past, I encountered fastq files where half the sequences where reverse-complemented. To avoid loosing data, I systematically search for reads in both directions. Most of the time, it's a waste of time, but I like to be sure.