# Autoref benchmark

The synthetic collections and the scorer, together with the run scripts for the benchmark in *Adding new transcripts and fusion
junctions to reference annotations from nanopore direct RNA reads with Autoref* (Shirokikh et al. 2026, bioRxiv).
Use these to rebuild the tuning collections and the mouse and *Arabidopsis* collections from their seeds,
run Autoref's outputs and the four assemblers from the set command lines the article used, and score any output by
the article's rules. The tables the article leaves out are in `tables/`.

## What is here

| Folder | Holds |
|---|---|
| `generator/` | the collection generator: planting (`gen_transcripts.py`), molecules (`drs_fragment.py`), errors (`apply_badread.sh`), orientation (`orient_reads.py`), the three standing checks, the manifest and read checks, `build_collection.sh` that runs them in order, and `mix_into_sample.sh` |
| `collections/` | for the rehearsal, earlier tuning, mouse and *Arabidopsis* collections: `recipe.txt` (seeds and options) and `MANIFEST.sha256` (the digests of the seven files a build writes) |
| `run_scripts/cmdlines/` | the set command lines of Autoref's three outputs (`autoref.sh`, `autoref_permissive.sh`, `autoref_maximal.sh`), of StringTie2, FLAIR, IsoQuant and Bambu, and LINDTIE's launch |
| `run_scripts/cmdlines/tuned/` | the four assemblers' tuned lines, FLAIR at its default support and at its authors' parameters |
| `run_scripts/cmdlines/authors_parameters/` | the lines run on H1975's spike-ins at the tools' authors' parameters and as LRGASP's entries' lines: the annotation's junctions as BED12 (`junctions_bed12.sh`), a second genome alignment guided by them (`genome_alignment_junctions.sh`), FLAIR's stringent collapse (`flair.sh`) and Bambu at NDR 0.2 (`bambu.sh`); IsoQuant runs its fixed line on the second alignment, and StringTie2's fixed line is its authors' parameters |
| `run_scripts/score_collection.sh` | scores every output on one collection |
| `scorer/` | the overlap rule's join, the novel view, the scores and intervals, ROC and precision-recall areas, the gene-level and feature rules, and the class tables |
| `tables/` | the held-out collection's classes against every output, H1975's spike-ins by output and run, the assemblers' tuning, the mouse and *Arabidopsis* collections by command line, each assembler's newest release, and the F1 bound of every command line on the mouse and *Arabidopsis* collections |

## Requirements

Python 3.9 or later (standard library only), samtools 1.21, minimap2 2.28 and Badread 0.4.1 for the generator. StringTie2 2.2.3,
FLAIR 2.0.0 with bedtools, IsoQuant 3.6.2 and Bambu 3.12.1 (R, Bioconductor) for the assemblers. LINDTIE v0.2.2 with
Nextflow 25.04.2 and Apptainer for LINDTIE. Autoref 1.9.4 from this repository's release (`../release/`, the archive
for your platform, checked with `SHA256SUMS`; the same files are on the repository's release page for 1.9.4), and
INDEGRA 1.2.0 (<https://github.com/Arnaroo/INDEGRA>) for the allocation that Autoref's transcript-space path reads.
gffread 0.12.9, minimap2 2.30 and T2GD's `sort` (1.21.3 ran here; 1.22.0 is released at <https://github.com/Arnaroo/T2GD>)
for the lines at the authors' parameters.

Run the commands below from this folder.

## Build a collection

| Collection | Target genome | Annotation | Foreign genome (decoy_species) |
|---|---|---|---|
| rehearsal | GRCh38 primary assembly | Ensembl release 114 | GRCm39 primary assembly |
| earlier tuning | GRCh38 primary assembly | Ensembl release 114 | GRCm39 primary assembly |
| mouse | GRCm39 primary assembly | Ensembl release 114 | GRCh38 primary assembly |
| *Arabidopsis* | TAIR10 | Ensembl Plants release 61 | GRCh38 primary assembly |

Each genome needs a samtools index (`.fai`) beside it.

```
bash generator/build_collection.sh --recipe collections/rehearsal/recipe.txt \
    --target-genome Homo_sapiens.GRCh38.dna.primary_assembly.fa \
    --target-gtf Homo_sapiens.GRCh38.114.gtf \
    --foreign-genome Mus_musculus.GRCm39.dna.primary_assembly.fa \
    --minimap2 minimap2 --badread badread --threads 8 --out-dir rehearsal
( cd rehearsal && sha256sum -c ../collections/rehearsal/MANIFEST.sha256 )
```

A build writes `truth_transcripts.fasta`, `truth.gff3` and `labels.tsv` (the planted set), `fragments.fasta` and
`fragments.tsv` (the molecules), `reads_raw.fastq` and `reads.fastq` (the reads, before and after orientation), and
`MANIFEST.sha256`. It stops if a class comes back short or a standing check does not pass. The earlier tuning
collection plants no variant rows, so the claims check's seven variant checks are inconclusive there and the build
goes on.

## Mix with a background run

`mix_into_sample.sh` aligns a collection's reads to the genome (the alignment Autoref's genome-space assembly, its
junction calls and the assemblers read) and to the transcriptome, and merges the latter with a background run's
transcriptome alignment for INDEGRA. The background runs of the human and *Arabidopsis* collections are in-house data,
to be released upon the article's publication; the mouse background run is in BioProject PRJNA1188790.

## Run the outputs

```
bash run_scripts/cmdlines/autoref.sh --autoref autoref --reads-table SAMPLE_allocated_reads.txt \
    --process-table SAMPLE_process.txt --reallocated-bam SAMPLE_final_reallocated.bam \
    --gtf ANNOTATION.gtf --genome GENOME.fa --genome-bam GENOME_ALIGNMENT.bam --out-dir arms/autoref
bash run_scripts/cmdlines/stringtie2.sh --genome-bam GENOME_ALIGNMENT.bam --gtf ANNOTATION.gtf --out-dir arms/stringtie2
bash run_scripts/cmdlines/flair.sh --genome-bam GENOME_ALIGNMENT.bam --genome GENOME.fa --gtf ANNOTATION.gtf \
    --reads reads.fastq --out-dir arms/flair
```

`autoref_permissive.sh` takes the same arguments as `autoref.sh`; `autoref_maximal.sh` also takes `--fastq`,
`--minimap2` and `--assembly-report` (the NCBI assembly report of GCF_000001405.40). `isoquant.sh` and `bambu.sh` take
the arguments of `flair.sh` without `--reads`. Every script runs with 16 threads unless given `--threads`.

## Score

```
bash run_scripts/score_collection.sh --labels rehearsal/labels.tsv --planted-gff3 rehearsal/truth.gff3 \
    --known-gtf Homo_sapiens.GRCh38.114.gtf --arms-dir arms --out-dir scores \
    [--lindtie-b LINDTIE_B_results.tsv --lindtie-s LINDTIE_S_results.tsv]
```

`--arms-dir` holds one folder per output, named as the command lines above name them (`autoref`,
`autoref_permissive`, `autoref_maximal`, `stringtie2`, `flair`, `isoquant`, `bambu`). The scorer writes the tool-level
tables in the raw and the novel view (`comparison.tsv`, `comparison_novel.tsv`), the per-class tables, the ROC and
precision-recall areas with their bootstrap intervals (`auc.tsv`), the gene-level and feature rules per output
(`sweep/`), and the class tables (`class_table.tsv`, `variant_class_table.tsv`).



## Licence

Code in this folder (`generator/`, `run_scripts/`, `scorer/`): MIT License (`LICENSE`).
Data in this folder (`collections/`, `tables/`): Creative Commons Attribution 4.0 International (`LICENSE-data`).

## Citation

Cite the article; see `../CITATION.cff`.
