# ZmTSSs_CAGE

Scripts to analyse maize CAGE data (Mejia-Guerra, Grotewold lab). The input is
eight SRA samples: B73 and Mo17, shoot and root, two replicates each. The
mapping between SRA number, sample and barcode is in `sample_barcode.csv`.

## Pipeline order

1. **Read preprocessing.** There are two routes for the same step, depending on
   where the files come from:
   - `quality_filtering_trimmed_sequence.py <multiplexed fastq> sample_barcode.csv`
     starts from the fastq holding every sample: it splits them by barcode,
     trims and filters by quality.
   - `barcode_sequence_trimmer.py <SRA prefix>` does the same for a sample
     already downloaded separately from SRA.

   Both write `<sample>_demultiplexed_trimmed_filtered.fastq`.
   `CAGE_alignment_pipeline.sh` uses the second one, inside its loop.

2. **Alignment and filtering.** `CAGE_alignment_pipeline.sh` aligns with bowtie2
   against the AGPv3 index, sorts and indexes with samtools and filters on
   MAPQ >= 20. It needs bowtie2, samtools and the genome index under
   `genome_index/AGPv3/ZmB73`.

The pipeline ends at step 2. Everything published came out of there.

## An idea that was never implemented

`MuMRescueLite.py` probabilistically reassigns reads that map to several places
in the genome instead of discarding them. It was kept here with the intention
of adding it to the pipeline, but it was never wired in: no script calls it and
nothing published depends on it.

Using it would take:

- A converter from BAM to the table it expects, with the columns tagID,
  mapPositions, chromosome, strand, start, stop and count. It does not exist in
  this repository.
- A port to Python 3: it uses `window/2` inside a `range()`, which in Python 3
  is a float and fails.

It is not my code: it is by Hashimoto, de Hoon and Faulkner (2009), under the
MIT licence. The notice is in the file header.

## Requirements

The code needs Python 3; dependencies are in `requirements.txt`. It also needs
bowtie2, samtools and the AGPv3 genome index.
