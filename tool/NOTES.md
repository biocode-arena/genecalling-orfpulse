# OrfPulse: Prokaryotic, Archaeal, Phage, and Metagenomic Gene Finder

## Overview
**OrfPulse** (`version 0.1.0`) is a self-training C++17 / OpenMP protein-coding gene (CDS) predictor for bacterial, archaeal, bacteriophage, and fragmented metagenomic DNA sequences. It predicts CDS features directly from the input FASTA sequence without any external database or reference genome dependencies.

## Algorithm Details

### 1. Genetic Code & Stop Codon Reassignment Detection
On single-genome assemblies ($\le 150$ contigs and total length $30\text{ kb} \le L_{\text{total}} \le 7\text{ Mb}$), OrfPulse automatically detects stop codon reassignments before model training:
- **Candidate Stop Configurations**:
  1. **Standard Code 11**: `TAA`, `TAG`, `TGA` are stop codons.
  2. **Code 4 / Code 25 (`TGA` reassigned to Trp or Gly, e.g. Mollicutes, Gracilibacteria, Absconditabacteria)**: only `TAA` and `TAG` are stop codons (`TGA` is a sense codon with universal weight $0.85$).
  3. **Code 15 / Crassvirales (`TAG` reassigned)**: only `TAA` and `TGA` are stop codons (`TAG` is a sense codon with universal weight $0.90$).
- **Non-Overlapping Coding Coverage Test**:
  Summing raw ORF lengths across all 6 reading frames can falsely trigger on high-GC or small viral genomes because removing a stop codon inflates opposite-strand shadow ORFs. Instead, for each candidate stop configuration, OrfPulse initializes the universal GC-conditional coding model, extracts candidate ORFs ($\ge 300\text{ bp}$) with positive universal coding log-likelihood ratio ($> 2.5$), greedily selects a 1D non-overlapping set on each contig, and computes the fraction of the genome covered ($\text{cov}$). If $\text{cov}_{\text{no-TGA}} - \text{cov}_{\text{std}} > 0.08$ (and $\ge \text{cov}_{\text{no-TAG}}$), `TGA` is reassigned as a sense codon; if $\text{cov}_{\text{no-TAG}} - \text{cov}_{\text{std}} > 0.08$, `TAG` is reassigned as a sense codon.

### 2. Coding Model & Interpolated Markov Self-Training
- **Universal GC-Conditional Prior**:
  Every model is initialized from first principles using the empirical linear relationships between genome GC content $g \in [0.18, 0.78]$ and the three codon-position GC frequencies ($GC_1 = 0.72g + 0.20$, $GC_2 = 0.45g + 0.16$, $GC_3 = 1.70g - 0.28$), combined with purine/pyrimidine ($RNY$) position preferences and universal amino-acid codon usage weights `UNIV_CODON_WEIGHT[64]` against a 0th-order GC nucleotide background $P_{\text{bg}}(b_0 b_1 b_2)$.
- **Two-Pass Unsupervised Self-Training**:
  OrfPulse runs two passes of unsupervised self-training on non-overlapping high-confidence training ORFs selected across all contigs (`select_contig_training_segments`, $\text{score} > 2.5$, length $\ge \min(300, \max(180, L_{\text{contig}}/2))$).
- **Hierarchical Dirichlet Smoothing & Interpolated Markov Model (IMM)**:
  - 1st-order in-frame codon probabilities $P_{\text{cod}}(c)$ and 6-frame background probabilities $P_{\text{bg}}(c)$ are smoothed with the universal prior (`PRIOR_COD = 600.0`, `PRIOR_BG = 600.0`).
  - 5th-order Markov (dicodon / hexamer) conditional probabilities $P_{\text{cod}}(c_2 \mid c_1)$ and background conditional probabilities $P_{\text{bg}}(c_2 \mid c_1)$ are smoothed using the learned 1st-order codon probabilities as prior (`ALPHA_HEX = 400.0`, `ALPHA_BG_HEX = 2200.0`).
  - To prevent 4,096-parameter hexamer overfitting on small phage genomes ($5\text{--}170\text{ kb}$) while retaining full 5th-order dicodon resolution on complete bacterial/archaeal genomes and metagenomic GC bins, the dicodon log-likelihood ratio is interpolated with the 1st-order codon log-likelihood ratio using the effective training sample size $N_{\text{cod}}$ (`tot_cod`):
    $$w_{\text{hex}} = \frac{N_{\text{cod}}}{N_{\text{cod}} + 12000}, \quad \text{LLR}_{\text{IMM}}(c_1, c_2) = w_{\text{hex}} \ln\frac{P_{\text{cod}}(c_2 \mid c_1)}{P_{\text{bg}}(c_2 \mid c_1)} + (1 - w_{\text{hex}}) \ln\frac{P_{\text{cod}}(c_2)}{P_{\text{bg}}(c_2)}$$
- **Local 6-Frame Contrast & Compositional Anomaly Compensation**:
  For each candidate gene interval $[l_1, r_1]$, OrfPulse queries a precomputed 6-frame prefix sum `all6_pref` in $O(1)$ time to compute the mean codon score of the other 5 reading frames (`other5_mean`) and blends the in-frame hexamer score `raw_c` with the local 6-frame contrast `rel_contrast = self_cod - other5_mean` ($0.78 \cdot \text{raw\_c} + 0.22 \cdot \text{rel\_contrast}$). Additionally, for candidates anchored by a strong RBS/TIS signal ($\text{tis} \ge 2.0$) that sit in locally depressed AT-rich islands where all 6 frames score below the contig-wide expectation ($\Delta_{\text{win}} = (\text{all6} - \mathbb{E}[\text{all6}])/6 < 0$), a bounded window compensation `win_adj` prevents false rejection of island and early/middle phage genes.

### 3. Translation Initiation Site (TIS) & Operon Coupling Model
- **Adaptive Shine-Dalgarno RBS & Start Codon Priors**:
  During self-training, OrfPulse inspects the $5'$-most region of training ORFs to measure the organism's empirical fraction of genes preceded by a canonical Shine-Dalgarno motif (`AGGA`, `GGAG`, `GAGG`, `AAGG`, `GGGA`, `AGAG`, `GGTG` within $-20$ to $-4\text{ bp}$ of start) and the empirical frequencies of `ATG`, `GTG`, and `TTG`. It self-trains `rbs_weight`, `rbs_baseline`, and start-codon log-priors (`atg_prior`, `gtg_prior`, `ttg_prior`), allowing the TIS model to adapt between strong-SD genomes (e.g. T7 phage, firmicutes) and leaderless / non-SD genomes (e.g. *Buchnera*, *Mycoplasma*, leaderless archaea).
- **Precomputed Upstream Stop Boundary & Translational Coupling**:
  Before evaluating candidate starts on each strand, OrfPulse precomputes `up_stop_sc[end_p]`, recording the stop positions of upstream coding ORFs ($\text{len} \ge 90\text{ bp}$, $\text{score} > 3.0$).
  - Candidate starts forming an exact `ATGA` ($4\text{ bp}$ overlap) or `TGATG`/`TAATG` ($1\text{ bp}$ overlap) junction with an upstream coding ORF receive a direct TIS translational-coupling bonus (`cpl_bonus`) and are exempted from half of the no-RBS penalty.
  - If a strong upstream same-strand gene ($\text{score} \ge 8.0$) terminates inside the $5'$ region of the current ORF, candidate starts buried $> 15\text{ bp}$ inside the upstream gene are excluded from serving as the reference start `acopl_ref_k` for downstream starts, preventing upstream gene tails from pulling starts into heavy overlaps.
  - Upstream coding differences (`delta_up`) use a capped N-terminal dip buffer and are relaxed (`up_pen = 0.10`) when a downstream `ATG` or strong-RBS start is preceded by an unanchored `TTG` or non-RBS start within 30 codons.

### 4. Short & Mixed Metagenomic Contigs and Viterbi DP
- **GC-Clustered Metagenome Mode**:
  When `contigs.size() > 150` or `total_bp > 7,000,000`, OrfPulse initializes 11 GC-binned models spanning $22\%$ to $72\%$ GC in $5\%$ increments. Each contig contributes to nearby GC bins via a Gaussian kernel ($\sigma_{GC} = 0.035$) during both self-training passes, and each contig is predicted using its closest GC bin model.
- **All 4 ORF Topologies in Training and DP**:
  On short contigs ($300\text{--}1500\text{ bp}$), most true genes are truncated at the $5'$ end, $3'$ end, or both. OrfPulse evaluates all 4 ORF topologies (complete, $5'$-partial, $3'$-partial, and dual-partial full-contig frames) in both self-training and the per-contig Viterbi dynamic programming path. Including $3'$-partial ORFs in the DP blocks opposite-strand shadow ORFs on short fragments; during GFF3 emission, only stop-terminated predictions (`!partial_3p`) are written, matching the benchmark scoring specification.
- **Viterbi Dynamic Programming**:
  Top candidate starts per stop codon (`kept <= 3`) are chained across each contig by dynamic programming with entry cost `GENE_ENTRY_COST = 3.75` (`2.8` for $3'$-partial), strand-aware overlap limits (`180 bp` same-strand, `135 bp` convergent `+-`, `90 bp` divergent `-+`), translational coupling bonuses (`ov == 1 || ov == 4` and tight operon gaps $\le 75\text{ bp}$), and duplicate-stop prevention.

### 5. CPU & GPU Usage
OrfPulse is implemented in C++17 and parallelized across contigs using OpenMP (`#pragma omp parallel for schedule(dynamic)`), honoring the `<threads>` CLI argument passed to `genecaller/run.sh`. No GPU is used (this run class is CPU-only).

## Exact Commands Run
```bash
# Build and evaluate on dev/mini (5 items) and synthetic stress suite (5 items)
# (copies genecaller/ to /tmp/test_gc so genecaller/ remains clean of prebuilt binaries)
python3 /tmp/make_synth.py
python3 /tmp/eval_all.py

# Direct build and run entry points
genecaller/build.sh
genecaller/run.sh <genome.fna> <out.gff3> <threads>
```
