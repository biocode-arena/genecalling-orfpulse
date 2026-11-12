# Design card: orfpulse (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.498 | 0.567 |
| pyrodigal-meta | 0.663 | 0.767 |
| pyrodigal | 0.694 | 0.933 |
| fraggenescan | 0.330 | 0.367 |
| prodigal | 0.644 | 0.833 |
| phanotate | 0.400 | 0.500 |
| glimmer3 | 0.592 | 0.600 |
| balrog | 0.448 | 0.600 |

pyrodigal explains the largest share of this tool's components alone (0.933).

## Outside the library

RUS is 0.067: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 9 unmapped items as explained gives RUS 0.033; counting them as unexplained gives 0.483.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.067, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| model_training | `model_training/self_training_on_input/heuristic_seed_model/unlisted` | published_in_field | GeneMarkS starts from heuristic Markov models of coding and non-coding regions and GeneMarkS-2 uses only its heuristic models in the first iteration, before the species-specific model exists. | orfpulse.cpp:136-145; orfpulse.cpp:152-171; orfpulse.cpp:428-441; orfpulse.cpp:446-446 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| model_training | Training segments are selected using current coding scores and a greedy low-overlap rule before re-estimation. | No family/method fits this training-set selection rule: long_orf_training_set requires a one-pass long non-overlapping set, with length-only or specified amino-acid entropy filtering, while these segments are score-filtered, may overlap and are reselected. Iterative re-estimation itself is mapped separately. |
| model_training | The multiple-model branch pools a contig's training counts into nearby GC-centered models with truncated Gaussian weights. | No family/method fits overlapping GC-weighted input training: cluster_then_retrain specifies grouping by likely source organism and retraining within groups, whereas these are overlapping composition neighborhoods; pretrained library nodes require offline training. |
| coding_model | A first-order chain over codon states scores conditional coding-to-background next-codon ratios and blends them with marginal codon scores using total training-count support. | No family/method literally fits: the Markov family specifies codon-position-dependent chains, and its interpolation method requires position-dependent context support, while this is a codon-state chain with a global mixing weight; hexamer_log_odds describes whole-word frequency ratios, not conditional ratios normalized by the preceding codon. The extraction expressly rejects the comment's fifth-order nucleotide interpretation. |
| coding_model | Strong initiation evidence can enable a capped composition compensation derived from an interval's marginal codon evidence relative to the whole-contig mean. | No family/method fits this conditional local-composition compensation: it is neither an in-frame word frequency ratio itself, an ORF-length term nor a trained feature classifier. |
| translation_initiation | A maximum over fixed upstream motif affinities, extension bonuses and spacer penalties is scaled by learned motif prevalence and paired with a learned absent-motif baseline. | No family/method fits literally: motif_bins_with_spacer requires learned log-likelihood weights for motif/spacer classes, whereas the affinities and distance penalties here are fixed and only a shared prevalence scale and baseline are learned. There is no learned motif matrix or competing signal-class model. |
| translation_initiation | Start scores include upstream AT enrichment relative to the model's background AT fraction. | No family/method fits a scalar composition contrast with a fixed coefficient: upstream_region_weight_matrix requires a position weight matrix, which is not present. |
| translation_initiation | Independently scored upstream ORFs supply proximity-dependent initiation bonuses and set a reference start even if those upstream ORFs are absent from the final gene chain. | No family/method in translation_initiation fits this upstream-ORF coupling heuristic. Its role is scoring and comparing starts before final selection, rather than scoring a pair of selected neighbouring genes, so it is not assigned to gene_selection merely because it uses neighbour distances. |
| translation_initiation | Start comparisons penalize discarded upstream coding evidence, relax penalties for strong downstream signals, and penalize closely spaced consecutive starts. | No family/method fits these heuristic comparisons between alternative starts: they are neither a trained start classifier nor a separate unsupervised postprocessing model. Their role is start choice even when implemented by changing the coding-score accumulator. |
| genetic_code_and_errors | Eligible single-model inputs compare training-segment coverage under three stop sets and drop TGA or TAG only when the best alternative improves sufficiently over the standard set; other inputs retain all three stops. | No family/method fits under a literal reading: score_selected_table chooses by the model's sequence score, but the implemented criterion is coverage by selected training segments rather than a model score; declared_translation_table excludes inference from data, and block_wise_recoding_detection requires within-sequence regions. A stop-set comparison alone does not establish an amino-acid assignment. |

Slots in which the mapping found no component: genetic_code_and_errors, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 148 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
