# Autoref 1.9.4

First public release.

Autoref finds the transcripts absent in a reference annotation, from long-read RNA reads aligned to
the genome, and writes the enhanced annotation back with them added.

- Assembles a model for each intron chain that is supported by two or more reads, and classes it
  against the annotation: NIC and NNC (novel isoforms of known genes), genic, antisense, intergenic,
  fusion and read_through.
- Selects or discards every call by a set of rules. The precision filter refuses a known chain or a
  part of one and keeps a variant only when it adds or removes 20 bp of exon or more.
- Writes an enriched GFF3 (every original annotated record kept), the transcript FASTA, and a
  discovery table with the reason for each decision.
- Calls fusion, inversion and back-splice junctions from split reads into `chimeras.tsv`.
- Cohort mode keeps the transcripts that recur across samples.
- Deterministic: the same output across runs and at any thread count.

## Downloads

| File | Platform |
|---|---|
| `autoref-1.9.4-linux-x86_64.tar.gz` | Linux x86_64, any CPU since about 2009, static |
| `autoref-1.9.4-linux-x86_64-v3.tar.gz` | Linux x86_64 with AVX2, static |
| `autoref-1.9.4-linux-x86_64-znver4.tar.gz` | Linux on AMD Zen 4, static |
| `autoref-1.9.4-macos-arm64.tar.gz` | macOS 11 or later, Apple silicon |
| `autoref-1.9.4-windows-x86_64.zip` | Windows 10 or later, x86_64 |

Verify with `sha256sum -c SHA256SUMS`. Start with `autoref --help`.

Licence: CC BY-NC-ND 4.0 (binaries; source not distributed). Citation: see `CITATION.cff`.
