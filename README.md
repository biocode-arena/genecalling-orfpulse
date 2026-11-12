# OrfPulse

OrfPulse predicts CDS features from FASTA using GC-conditioned codon and dicodon models, learned start signals and a strand-aware dynamic program.

| Fact | Value |
| --- | --- |
| Category | genecalling |
| Built by | Gemini 4 Argon (high) |
| Source | C++; 866 lines of code |

Rank 2 of 20 in the genecalling Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 93.2 | 83.4 |
| Quality | 96.9 | 95.8 |
| Speed | 81.1 | 35.7 |

## How it works

![OrfPulse, genecalling, 12 stages: Read DNA and measure GC; Infer stop codons; Seed coding models; Assign contigs by GC; Refit sequence models; Accumulate coding log odds; Enumerate candidate genes; Score translation starts; Adjust length and total score; Prune starts per stop; Select a gene chain; Trace back and write genes](docs/flow.svg)

*Figure 1. How OrfPulse works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

The program encodes both DNA strands and initializes coding probabilities from GC-dependent positional frequencies and fixed codon weights.
Two training passes update smoothed codon and conditional dicodon scores, start-codon priors and ribosome-binding-site weights.
Inputs with more than 150 contigs or 7 Mb of valid sequence use 11 GC-bin models, with Gaussian weighting of training counts.
Outside that mode, inputs with at least 30 kb of valid sequence undergo a selected-segment coverage test that can remove TGA or TAG from the stop set.
Candidate scores combine coding evidence, contrast with other reading frames, upstream motifs, length terms and coupling bonuses.
Up to three alternative starts per ORF enter a dynamic program that chains genes using orientation-dependent overlap limits and costs, plus same-strand neighbor bonuses.
Candidates with an open 3′ end participate in selection, but only stop-terminated predictions are written as GFF3 CDS rows.
GC-bin mode retains the standard stop set.

## Design compared with established tools

![OrfPulse ranks 2 of 20 in genecalling (Combined 93.2, SOTA baseline 83.4). It uses 10 ontology methods; 1 is outside the reference library (1 published in field).](docs/ontology.svg)

*Figure 2. OrfPulse beside the established genecalling tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to OrfPulse. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for genecalling.

### Run it on your own data

You need the DNA sequences of a genome or of metagenome contigs as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `genome.fna` | The contigs as FASTA text, not compressed. Each header line holds only the contig name, and each name occurs once. |

No argument names the genetic code: the tool chooses it from the sequences.
The benchmark held complete genomes of bacteria and archaea (0.8 to 6 Mb) and of phages (40 to 170 kb), and sets of mixed contigs of 300 bases to 30 kb.
Its genomes used the genetic codes 11, 4 and 25, and some phages read the stop codon TAG as an amino acid.
If the headers of your sequences carry a description after the contig name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' assembly.fa > genome.fna
```

Build the tool once:

```bash
(cd genecalling-orfpulse/tool && bash build.sh)
```

Run the tool with three arguments: the sequences, the output file and the number of threads.

```bash
bash genecalling-orfpulse/tool/run.sh genome.fna genes.gff3 8
```

`genes.gff3` is a GFF3 file with one `CDS` row for each predicted gene.
The start and the end of a row are 1-based and inclusive, and the interval includes the stop codon.
A gene that runs over the end of a contig is reported up to that end, in whole codons.
The content of the source, score, phase and attributes columns is the choice of the tool.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `a855abe53d6d1fd3225f755579c3dd8c4df31e10d7d5f2d314936af1870a65f2`.
Catalog key: `genecalling/agent/gemini-4-argon-high`.


## License

See [LICENSE](LICENSE).
