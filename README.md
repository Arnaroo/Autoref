# Autoref

**Transcript and fusion discovery from long-read RNA alignments.**

Version 1.9.4 | Linux, macOS, Windows | one executable, no dependencies | CC BY-NC-ND 4.0

Autoref finds the transcripts absent in a reference annotation. It assembles them from long reads
aligned to the genome, selects or discards each one by a set of rules against the annotation, and
writes the enhanced annotation back with the new transcripts added. Every original annotated record is kept. Junctions between two parts of one read, such as
fusions, inversions and back-splices, are reported in a table of their own.

![What Autoref does](figures/overview.png)

## The problem it solves

A quantifier can assign a read only to a transcript its reference contains. Reads of a missing
transcript are left unplaced or credited to a wrong annotated relative. Reads that stop where the molecule
broke can make a fragment of a known transcript look like a new one. Fusions and circular RNAs join
two places that no single colinear annotated model connects.

![Reads of transcripts absent in the annotation](figures/problem.png)

Autoref builds a model for each intron chain that is supported by two or more reads. It refuses a model whose
chain appears to be an annotated chain or a contiguous part of one. It keeps a variant of a known transcript only
when the variant adds or removes at least 20 bp of exon. Every decision is an explicit rule with a
named threshold; there is no fitting or otherwise probabilistic inference. The discovery table records the reason for each call.

![One locus, before and after](figures/example.png)

## Install

Download the archive for your platform from the release page and check it against `SHA256SUMS`:

| Archive | Platform |
|---|---|
| `autoref-1.9.4-linux-x86_64.tar.gz` | Linux x86_64, any CPU since about 2009 (statically linked) |
| `autoref-1.9.4-linux-x86_64-v3.tar.gz` | Linux x86_64 with AVX2 (Intel Haswell, AMD Zen and later), statically linked |
| `autoref-1.9.4-linux-x86_64-znver4.tar.gz` | Linux on AMD Zen 4 (AVX-512), statically linked |
| `autoref-1.9.4-macos-arm64.tar.gz` | macOS 11 or later on Apple silicon |
| `autoref-1.9.4-windows-x86_64.zip` | Windows 10 or later, x86_64 |

```sh
sha256sum -c SHA256SUMS --ignore-missing
tar xzf autoref-1.9.4-linux-x86_64.tar.gz
./autoref-1.9.4-linux-x86_64/autoref --version
```

On macOS, check the archive with `shasum -a 256 -c SHA256SUMS` instead. All three Linux builds give
the same output; if unsure, take the first. On macOS, a downloaded binary that will not start may
need `xattr -d com.apple.quarantine autoref`. The binaries are not notarised.

## Inputs

| Option | What |
|---|---|
| `--genomic-bam` | the reads aligned to the genome by a spliced aligner, for example `minimap2 -ax splice -uf -k14` for nanopore direct RNA |
| `--annotation` | the reference annotation, GTF or GFF3 |
| `--genome` | the genome FASTA |
| `--reads`, `--process`, `--bam` | the reads' transcript assignments and per-transcript integrity, in the format [INDEGRA](https://github.com/Arnaroo/INDEGRA) writes (`allocated_reads.txt`, `process.txt` and its transcriptome BAM) |

`autoref help inputs` describes each one.

## Run

The recommended run, the operating point:

```sh
autoref --reads s_allocated_reads.txt --process s_process.txt --bam s.transcriptome.bam \
        --annotation ref.gtf --genome genome.fa --genomic-bam s.genome.bam \
        --genic-denovo --splice-graph-split --precision-gate strict --threads 8 \
        --out-gff enriched.gff3 --out-fasta enriched.fa \
        --discoveries discoveries.tsv --out-summary summary.tsv
```

| Output | What |
|---|---|
| `enriched.gff3` | the annotation with one `AUTOREF_` transcript per call appended; every reference record kept |
| `enriched.fa` | the sequence of every transcript, annotated and new |
| `discoveries.tsv` | one row per call: coordinates, exons, category (NIC, NNC, genic, antisense, intergenic, fusion, read_through), read support, score, the reason for its decision, biotype and coding estimate, the precision filter's verdict |
| `chimeras.tsv` | junction calls from split reads: fusion candidates, inversions, back-splices (beside `enriched.gff3`) |
| `summary.tsv` | counts by category and decision, including what each rule refused |

The output is the same across runs and at any thread count. Every output file starts with three
comment lines beginning `#`; remove them with `grep -v '^#'` for a tool that does not skip them.

## Help

| Command | Shows |
|---|---|
| `autoref --help` | usage, the recommended run and the key options |
| `autoref help options` | every option, grouped |
| `autoref help gates` | the rules that keep or refuse a call |
| `autoref help <topic>` | one topic: inputs, outputs, gates, junctions, tiers, preset, biotype, exit |

## Benchmark

The repository's `benchmark/` folder holds the benchmark, described in `benchmark/README.md`. Its
code is under the MIT licence (`benchmark/LICENSE`) and its data under CC BY 4.0
(`benchmark/LICENSE-data`).

## Citation

If you use Autoref in published work, please cite:

> Shirokikh NE, et al. Adding new transcripts and fusion junctions to reference annotations from
> nanopore direct RNA reads with Autoref. bioRxiv (2026). doi: [DOI to be added]

`CITATION.cff` holds the same reference.

Every release is archived at Zenodo: [doi:10.5281/zenodo.24894871](https://doi.org/10.5281/zenodo.24894871).

## Licence

The Autoref binaries and this documentation are released under the Creative Commons
Attribution-NonCommercial-NoDerivatives 4.0 International licence (`LICENSE`). The source code is
not distributed. Third-party components linked into the binaries keep their own licences (`NOTICE`).

Copyright (C) The authors at Biocodecs

Development of this tool was supported by UWA and CNRS. For commercial use or other licensing opportunities, please contact UWA and CNRS.

Companies can try the tool for non-commercial purposes for 2 weeks, after which the use will default to commercial and licensing must be sought.
