Welcome! This wiki will present a complete example of metabarcoding pipeline, or at least my version of it.

Please feel free to comment or to contact me to discuss the different steps of the pipeline. Sequencing technologies change rapidly and the metabarcoding community is still far from having established a set of good practices for OTU picking. We should definitively have an open discussion about it.

I intend to keep that page in sync with my own work, and to update it when new software versions or new publications rock the metabarcoding world. For example future `vsearch` improvements (e.g., [the ability to read from pipes](https://github.com/torognes/vsearch/issues/39)) might simplify the pipeline by eliminating the need for temporary files.

# Requirements and dependencies

You will need to install [vsearch](https://github.com/torognes/vsearch), [cutadapt](https://github.com/marcelm/cutadapt/) and [swarm](https://github.com/torognes/swarm).

You will also need `python 2.7` (not tested with python 3) and a recent version of `bash`. MacOS users beware, Apple's Terminal provides an old version of `bash` (version 3). I'll try not to use `bash` version 4 specific code, but I might accidentally do it.

# Environmental study

You will also need metabarcoding data. We are going to work with an Illumina HiSeq dataset of environmental sequences amplified from 29 samples, using the following rRNA 18S primers: FORWARD `5'-CCCTGCCHTTTGTACACAC-3'` and REVERSE `5'-GTAGGTGAACCTGCRGAAGG-3'`. The sequencing company sent us two fastq files: `R1.fq.bz2` and `R2.fq.bz2`.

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

