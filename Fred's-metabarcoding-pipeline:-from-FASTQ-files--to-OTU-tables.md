Welcome! This wiki will present a complete example of metabarcoding pipeline, or at least my version of it.

Please feel free to comment or to contact me to discuss the different steps of the pipeline. Sequencing technologies change rapidly and the metabarcoding community is still far from having established a set of good practices for OTU picking. We should definitively have an open discussion about it.

I intend to keep that page in sync with my own work, and to update it when new software versions or new publications rock the metabarcoding world. For example future `vsearch` improvements (e.g., [the ability to read from pipes](https://github.com/torognes/vsearch/issues/39)) might simplify the pipeline by eliminating the need for temporary files.

# Requirements and dependencies

You will need to install [vsearch](https://github.com/torognes/vsearch), [cutadapt](https://github.com/marcelm/cutadapt/) and [swarm](https://github.com/torognes/swarm).

You will also need `python 2.7` (not tested with python 3) and a recent version of `bash`. MacOS users beware, Apple's Terminal provides an old version of `bash` (version 3). I'll try not to use `bash` version 4 specific code, but I might accidentally do it. 