#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <string>
#include <unordered_set>
#include <vector>

struct Contig {
    std::string name;
    std::string seq;
    std::vector<uint8_t> fseq; // 0=A, 1=C, 2=G, 3=T, 4=N
    std::vector<uint8_t> rseq;
    double gc = 0.5;
};

static inline uint8_t base_to_int(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

static inline int get_codon(const std::vector<uint8_t>& s, int pos) {
    if (pos < 0 || pos + 2 >= (int)s.size()) return -1;
    uint8_t b0 = s[pos], b1 = s[pos + 1], b2 = s[pos + 2];
    if ((b0 | b1 | b2) >= 4) return -1;
    return (b0 << 4) | (b1 << 2) | b2;
}

constexpr int CODON_TAA = 48;
constexpr int CODON_TAG = 50;
constexpr int CODON_TGA = 56;
constexpr int CODON_ATG = 14;
constexpr int CODON_GTG = 46;
constexpr int CODON_TTG = 62;

struct StopConfig {
    bool taa = true;
    bool tag = true;
    bool tga = true;
    inline bool is_stop(int c) const {
        return (c == CODON_TAA && taa) || (c == CODON_TAG && tag) || (c == CODON_TGA && tga);
    }
};

static inline bool is_start(int c) {
    return c == CODON_ATG || c == CODON_GTG || c == CODON_TTG;
}

static const double UNIV_CODON_WEIGHT[64] = {
    1.15, 0.95, 1.15, 0.95, // AAA(K), AAC(N), AAG(K), AAT(N)
    1.05, 1.10, 1.00, 1.05, // ACA(T), ACC(T), ACG(T), ACT(T)
    0.75, 0.85, 0.65, 0.85, // AGA(R), AGC(S), AGG(R), AGT(S)
    0.75, 1.15, 0.95, 1.20, // ATA(I), ATC(I), ATG(M), ATT(I)
    0.95, 0.80, 1.05, 0.80, // CAA(Q), CAC(H), CAG(Q), CAT(H)
    0.90, 0.85, 0.95, 0.90, // CCA(P), CCC(P), CCG(P), CCT(P)
    0.85, 1.05, 0.95, 1.05, // CGA(R), CGC(R), CGG(R), CGT(R)
    0.85, 1.10, 1.25, 1.10, // CTA(L), CTC(L), CTG(L), CTT(L)
    1.35, 1.20, 1.30, 1.20, // GAA(E), GAC(D), GAG(E), GAT(D)
    1.30, 1.35, 1.30, 1.35, // GCA(A), GCC(A), GCG(A), GCT(A)
    1.25, 1.35, 1.15, 1.35, // GGA(G), GGC(G), GGG(G), GGT(G)
    1.10, 1.25, 1.20, 1.30, // GTA(V), GTC(V), GTG(V), GTT(V)
    0.05, 0.90, 0.05, 0.90, // TAA(*), TAC(Y), TAG(*), TAT(Y)
    0.90, 0.95, 0.85, 0.95, // TCA(S), TCC(S), TCG(S), TCT(S)
    0.05, 0.55, 0.65, 0.55, // TGA(*), TGC(C), TGG(W), TGT(C)
    1.05, 1.05, 1.05, 1.05  // TTA(L), TTC(F), TTG(L), TTT(F)
};

// Raw Shine-Dalgarno RBS affinity score (before organism-specific scaling)
static inline double raw_rbs_affinity(const std::vector<uint8_t>& s, int start_pos) {
    double best = 0.0;
    int lo = std::max(0, start_pos - 20);
    int hi = std::max(0, start_pos - 4);
    for (int p = lo; p + 3 <= hi; ++p) {
        int c0 = s[p], c1 = s[p+1], c2 = s[p+2], c3 = s[p+3];
        double m = 0.0;
        if (c0 == 0 && c1 == 2 && c2 == 2 && c3 == 0) m = 2.6;      // AGGA
        else if (c0 == 2 && c1 == 2 && c2 == 0 && c3 == 2) m = 2.9; // GGAG
        else if (c0 == 2 && c1 == 0 && c2 == 2 && c3 == 2) m = 2.4; // GAGG
        else if (c0 == 0 && c1 == 0 && c2 == 2 && c3 == 2) m = 1.6; // AAGG
        else if (c0 == 2 && c1 == 2 && c2 == 2 && c3 == 0) m = 1.4; // GGGA
        else if (c0 == 0 && c1 == 2 && c2 == 0 && c3 == 2) m = 1.1; // AGAG
        else if (c0 == 2 && c1 == 2 && c2 == 3 && c3 == 2) m = 1.2; // GGTG
        if (m > 0.0) {
            if (p + 4 <= hi && (s[p+4] == 2 || s[p+4] == 0)) m += 0.7;
            if (p + 5 <= hi && s[p+4] == 2 && s[p+5] == 2) m += 0.5;
            int dist = start_pos - (p + 4);
            double dist_pen = 0.0;
            if (dist < 5) dist_pen = -0.35 * (5 - dist);
            else if (dist > 10) dist_pen = -0.28 * (dist - 10);
            best = std::max(best, std::max(0.0, m + dist_pen));
        }
    }
    return best;
}

static inline double upstream_at_fraction(const std::vector<uint8_t>& s, int start_pos) {
    int lo = std::max(0, start_pos - 18);
    int hi = std::max(0, start_pos - 1);
    if (hi <= lo) return 0.5;
    int at = 0, tot = 0;
    for (int p = lo; p < hi; ++p) {
        if (s[p] < 4) {
            tot++;
            if (s[p] == 0 || s[p] == 3) at++;
        }
    }
    return tot ? (double)at / tot : 0.5;
}

struct CodingModel {
    double gc = 0.5;
    StopConfig stops;
    std::array<double, 64> cod_prob{};
    std::array<double, 64> bg_prob{};
    std::array<double, 64> cod_llr{};
    std::array<double, 4096> hex_llr{};

    // Self-trained TIS parameters
    double rbs_weight = 0.80;
    double rbs_baseline = -0.80;
    double atg_prior = 1.70;
    double gtg_prior = -0.20;
    double ttg_prior = -1.10;
    double at_up_weight = 0.60;

    void init_universal(double g, StopConfig sc) {
        gc = std::clamp(g, 0.18, 0.78);
        stops = sc;
        double gc1 = std::clamp(0.72 * gc + 0.20, 0.24, 0.78);
        double gc2 = std::clamp(0.45 * gc + 0.16, 0.22, 0.58);
        double gc3 = std::clamp(1.70 * gc - 0.28, 0.06, 0.94);

        double p1[4] = {0.58 * (1.0 - gc1), 0.38 * gc1, 0.62 * gc1, 0.42 * (1.0 - gc1)};
        double p2[4] = {0.54 * (1.0 - gc2), 0.58 * gc2, 0.42 * gc2, 0.46 * (1.0 - gc2)};
        double p3[4] = {0.44 * (1.0 - gc3), 0.52 * gc3, 0.48 * gc3, 0.56 * (1.0 - gc3)};
        double bg[4] = {0.5 * (1.0 - gc), 0.5 * gc, 0.5 * gc, 0.5 * (1.0 - gc)};

        double sum_c = 0.0, sum_b = 0.0;
        for (int c = 0; c < 64; ++c) {
            int b0 = (c >> 4) & 3;
            int b1 = (c >> 2) & 3;
            int b2 = c & 3;
            bg_prob[c] = bg[b0] * bg[b1] * bg[b2];
            sum_b += bg_prob[c];
            if (stops.is_stop(c)) {
                cod_prob[c] = 1e-6;
            } else {
                double w = UNIV_CODON_WEIGHT[c];
                if (c == CODON_TGA && !stops.tga) w = 0.85;
                if (c == CODON_TAG && !stops.tag) w = 0.90;
                cod_prob[c] = p1[b0] * p2[b1] * p3[b2] * w;
            }
            sum_c += cod_prob[c];
        }
        for (int c = 0; c < 64; ++c) {
            cod_prob[c] /= sum_c;
            bg_prob[c] /= sum_b;
            cod_llr[c] = stops.is_stop(c) ? -10.0 : std::log(cod_prob[c] / bg_prob[c]);
        }
        for (int c1 = 0; c1 < 64; ++c1) {
            for (int c2 = 0; c2 < 64; ++c2) {
                hex_llr[(c1 << 6) | c2] = cod_llr[c2];
            }
        }
    }

    void update_from_counts(
        const std::array<double, 64>& emp_cod,
        const std::array<double, 64>& emp_bg_cod,
        const std::array<double, 4096>& emp_hex,
        const std::array<double, 4096>& emp_bg_hex
    ) {
        std::array<double, 64> u_cod = cod_prob;
        std::array<double, 64> u_bg = bg_prob;

        double tot_cod = 0.0, tot_bg = 0.0;
        for (int c = 0; c < 64; ++c) {
            tot_cod += emp_cod[c];
            tot_bg += emp_bg_cod[c];
        }
        constexpr double PRIOR_COD = 600.0;
        constexpr double PRIOR_BG = 600.0;
        for (int c = 0; c < 64; ++c) {
            if (stops.is_stop(c)) {
                cod_prob[c] = 1e-6;
            } else {
                cod_prob[c] = (emp_cod[c] + PRIOR_COD * u_cod[c]) / (tot_cod + PRIOR_COD);
            }
            bg_prob[c] = (emp_bg_cod[c] + PRIOR_BG * u_bg[c]) / (tot_bg + PRIOR_BG);
            cod_llr[c] = stops.is_stop(c) ? -10.0 : std::log(cod_prob[c] / bg_prob[c]);
        }

        constexpr double ALPHA_HEX = 400.0;
        constexpr double ALPHA_BG_HEX = 2200.0;
        for (int c1 = 0; c1 < 64; ++c1) {
            double row_cod = 0.0, row_bg = 0.0;
            for (int c2 = 0; c2 < 64; ++c2) {
                if (!stops.is_stop(c2)) row_cod += emp_hex[(c1 << 6) | c2];
                row_bg += emp_bg_hex[(c1 << 6) | c2];
            }
            for (int c2 = 0; c2 < 64; ++c2) {
                if (stops.is_stop(c2)) {
                    hex_llr[(c1 << 6) | c2] = -10.0;
                } else {
                    double p_cond_cod = (emp_hex[(c1 << 6) | c2] + ALPHA_HEX * cod_prob[c2]) / (row_cod + ALPHA_HEX);
                    double p_cond_bg = (emp_bg_hex[(c1 << 6) | c2] + ALPHA_BG_HEX * bg_prob[c2]) / (row_bg + ALPHA_BG_HEX);
                    double w_hex = tot_cod / (tot_cod + 12000.0);
                    hex_llr[(c1 << 6) | c2] = w_hex * std::log(p_cond_cod / p_cond_bg) + (1.0 - w_hex) * cod_llr[c2];
                }
            }
        }
    }

    inline double score_tis(const std::vector<uint8_t>& s, int spos, int scod) const {
        double st = (scod == CODON_ATG) ? atg_prior : (scod == CODON_GTG ? gtg_prior : ttg_prior);
        double rbs_raw = raw_rbs_affinity(s, spos);
        double rbs = (rbs_raw > 0.0) ? (rbs_weight * rbs_raw) : rbs_baseline;
        double at_up = upstream_at_fraction(s, spos) - (1.0 - gc);
        // Subtract 1.15 baseline so an average start without RBS does not inflate short intergenic ORFs
        return st + rbs + at_up_weight * at_up - 1.15;
    }
};

struct TrainingSegment {
    int contig_idx;
    int strand; // 0='+', 1='-'
    int start_pos; // 0-based on s
    int end_pos;   // 0-based exclusive on s
    int left_1;    // 1-based on contig
    int right_1;   // 1-based on contig
    bool has_true_5p;
    double score;
};

struct CandidateGene {
    int contig_idx;
    int left;   // 1-based inclusive on contig
    int right;  // 1-based inclusive on contig
    char strand; // '+' or '-'
    int stop_key; // right on '+', left on '-'
    bool partial_5p;
    bool partial_3p;
    double coding_score;
    double start_score;
    double total_score;
};

static std::vector<TrainingSegment> select_contig_training_segments(
    int ci, const Contig& c, const CodingModel& model, int min_len_nt
) {
    int n = (int)c.fseq.size();
    std::vector<TrainingSegment> segs;
    if (n < min_len_nt) return segs;

    for (int strand = 0; strand < 2; ++strand) {
        const auto& s = (strand == 0) ? c.fseq : c.rseq;
        for (int frame = 0; frame < 3; ++frame) {
            int num_codons = (n - frame) / 3;
            if (num_codons * 3 < min_len_nt) continue;

            int orf_begin_k = 0;
            int first_start_k = 0;
            bool has_start = true;
            bool is_edge_5p = true;

            auto flush_segment = [&](int end_k) {
                if (!has_start) return;
                int len_nt = (end_k - first_start_k) * 3;
                if (len_nt < min_len_nt) return;
                double sc = 0.0;
                int prev_cod = -1;
                for (int k = first_start_k; k < end_k; ++k) {
                    int cod = get_codon(s, frame + k * 3);
                    if (cod < 0) { prev_cod = -1; continue; }
                    if (prev_cod >= 0) sc += model.hex_llr[(prev_cod << 6) | cod];
                    else sc += model.cod_llr[cod];
                    prev_cod = cod;
                }
                if (sc > 2.5) {
                    int s0 = frame + first_start_k * 3;
                    int e0 = frame + end_k * 3;
                    int l1 = (strand == 0) ? (s0 + 1) : (n - e0 + 1);
                    int r1 = (strand == 0) ? e0 : (n - s0);
                    segs.push_back({ci, strand, s0, e0, l1, r1, !is_edge_5p, sc});
                }
            };

            for (int k = 0; k < num_codons; ++k) {
                int cod = get_codon(s, frame + k * 3);
                if (model.stops.is_stop(cod)) {
                    flush_segment(k);
                    orf_begin_k = k + 1;
                    has_start = false;
                    is_edge_5p = false;
                } else if (!has_start && is_start(cod)) {
                    first_start_k = k;
                    has_start = true;
                    is_edge_5p = false;
                } else if (orf_begin_k == 0 && is_edge_5p && is_start(cod) && k <= 15) {
                    // Use the first actual start codon near the 5' contig end if present
                    first_start_k = k;
                    is_edge_5p = false;
                }
            }
            flush_segment(num_codons);
        }
    }

    std::sort(segs.begin(), segs.end(), [](const TrainingSegment& a, const TrainingSegment& b) {
        return a.score > b.score;
    });

    std::vector<TrainingSegment> chosen;
    for (const auto& seg : segs) {
        int ov = 0;
        for (const auto& ch : chosen) {
            int l = std::max(seg.left_1, ch.left_1);
            int r = std::min(seg.right_1, ch.right_1);
            if (r >= l) ov += (r - l + 1);
        }
        if (ov < 45) {
            chosen.push_back(seg);
        }
    }
    return chosen;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <genome.fna> <out.gff3> [threads]\n";
        return 1;
    }
    std::string genome_path = argv[1];
    std::string out_path = argv[2];
    int threads = (argc >= 4) ? std::max(1, std::atoi(argv[3])) : 8;
    omp_set_num_threads(threads);

    std::ifstream in(genome_path);
    if (!in) {
        std::cerr << "Failed to open " << genome_path << "\n";
        return 1;
    }

    std::vector<Contig> contigs;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            std::string name;
            size_t i = 1;
            while (i < line.size() && std::isspace((unsigned char)line[i])) ++i;
            while (i < line.size() && !std::isspace((unsigned char)line[i])) {
                name.push_back(line[i]);
                ++i;
            }
            contigs.push_back({name, "", {}, {}, 0.5});
        } else if (!contigs.empty()) {
            contigs.back().seq += line;
        }
    }
    in.close();

    size_t total_bp = 0;
    size_t total_gc = 0;
    for (auto& c : contigs) {
        int n = (int)c.seq.size();
        c.fseq.resize(n);
        c.rseq.resize(n);
        size_t gc = 0, valid = 0;
        for (int i = 0; i < n; ++i) {
            uint8_t b = base_to_int(c.seq[i]);
            c.fseq[i] = b;
            c.rseq[n - 1 - i] = (b < 4) ? (3 - b) : 4;
            if (b < 4) {
                valid++;
                if (b == 1 || b == 2) gc++;
            }
        }
        c.gc = valid ? (double)gc / valid : 0.5;
        total_bp += valid;
        total_gc += gc;
    }
    double global_gc = total_bp ? (double)total_gc / total_bp : 0.5;
    bool is_metagenome = (contigs.size() > 150) || (total_bp > 7000000);

    // 1. Detect genetic code on single-genome items >= 30 kb
    StopConfig global_stops{true, true, true};
    if (!is_metagenome && total_bp >= 30000) {
        auto eval_stop_cov = [&](StopConfig sc) {
            CodingModel m;
            m.init_universal(global_gc, sc);
            size_t covered_bp = 0;
            #pragma omp parallel for reduction(+:covered_bp) schedule(dynamic)
            for (int ci = 0; ci < (int)contigs.size(); ++ci) {
                auto chosen = select_contig_training_segments(ci, contigs[ci], m, 300);
                for (const auto& seg : chosen) {
                    covered_bp += (seg.right_1 - seg.left_1 + 1);
                }
            }
            return (double)covered_bp / std::max<size_t>(1, total_bp);
        };
        double cov_std = eval_stop_cov({true, true, true});
        double cov_no_tga = eval_stop_cov({true, true, false});
        double cov_no_tag = eval_stop_cov({true, false, true});

        if (cov_no_tga - cov_std > 0.08 && cov_no_tga >= cov_no_tag) {
            global_stops.tga = false;
        } else if (cov_no_tag - cov_std > 0.08 && cov_no_tag > cov_no_tga) {
            global_stops.tag = false;
        }
    }

    // 2. Set up GC-binned models
    std::vector<CodingModel> models;
    if (!is_metagenome) {
        CodingModel m;
        m.init_universal(global_gc, global_stops);
        models.push_back(m);
    } else {
        for (int b = 0; b < 11; ++b) {
            double g = 0.22 + b * 0.05;
            CodingModel m;
            m.init_universal(g, global_stops);
            models.push_back(m);
        }
    }

    auto get_model_idx = [&](double c_gc) -> int {
        if (models.size() == 1) return 0;
        int idx = (int)std::round((c_gc - 0.22) / 0.05);
        return std::clamp(idx, 0, (int)models.size() - 1);
    };

    // Two-pass self-training of 5th-order Markov models + TIS/RBS models
    for (int pass = 0; pass < 2; ++pass) {
        int num_m = (int)models.size();
        std::vector<std::array<double, 64>> emp_cod(num_m);
        std::vector<std::array<double, 64>> emp_bg_cod(num_m);
        std::vector<std::array<double, 4096>> emp_hex(num_m);
        std::vector<std::array<double, 4096>> emp_bg_hex(num_m);
        std::vector<double> sd_pos_hits(num_m, 0.0), sd_pos_tot(num_m, 0.0);
        std::vector<double> atg_cnt(num_m, 0.0), gtg_cnt(num_m, 0.0), ttg_cnt(num_m, 0.0);
        for (int m = 0; m < num_m; ++m) {
            emp_cod[m].fill(0.0);
            emp_bg_cod[m].fill(0.0);
            emp_hex[m].fill(0.0);
            emp_bg_hex[m].fill(0.0);
        }

        std::vector<std::vector<TrainingSegment>> all_segs(contigs.size());
        #pragma omp parallel for schedule(dynamic)
        for (int ci = 0; ci < (int)contigs.size(); ++ci) {
            int midx = get_model_idx(contigs[ci].gc);
            int min_train_len = std::min(300, std::max(180, (int)contigs[ci].fseq.size() / 2));
            all_segs[ci] = select_contig_training_segments(ci, contigs[ci], models[midx], min_train_len);
        }

        for (int ci = 0; ci < (int)contigs.size(); ++ci) {
            const auto& c = contigs[ci];
            int n = (int)c.fseq.size();
            std::array<double, 64> c_bg_cod{};
            std::array<double, 4096> c_bg_hex{};
            c_bg_cod.fill(0.0);
            c_bg_hex.fill(0.0);
            for (int strand = 0; strand < 2; ++strand) {
                const auto& s = (strand == 0) ? c.fseq : c.rseq;
                for (int pos = 0; pos + 2 < n; ++pos) {
                    int cod1 = get_codon(s, pos);
                    if (cod1 >= 0) {
                        c_bg_cod[cod1] += 1.0;
                        if (pos + 5 < n) {
                            int cod2 = get_codon(s, pos + 3);
                            if (cod2 >= 0) c_bg_hex[(cod1 << 6) | cod2] += 1.0;
                        }
                    }
                }
            }

            std::array<double, 64> c_cod{};
            std::array<double, 4096> c_hex{};
            c_cod.fill(0.0);
            c_hex.fill(0.0);
            double c_sd_hits = 0.0, c_sd_tot = 0.0;
            double c_atg = 0.0, c_gtg = 0.0, c_ttg = 0.0;

            for (const auto& seg : all_segs[ci]) {
                const auto& s = (seg.strand == 0) ? c.fseq : c.rseq;
                int prev_cod = -1;
                for (int pos = seg.start_pos + 3; pos + 2 < seg.end_pos; pos += 3) {
                    int cod = get_codon(s, pos);
                    if (cod >= 0) {
                        c_cod[cod] += 1.0;
                        if (prev_cod >= 0) c_hex[(prev_cod << 6) | cod] += 1.0;
                    }
                    prev_cod = cod;
                }
                if (seg.has_true_5p && seg.start_pos >= 20) {
                    // Check best SD among starts in [seg.start_pos .. seg.start_pos + 45]
                    int best_spos = seg.start_pos;
                    double best_rbs = raw_rbs_affinity(s, seg.start_pos);
                    for (int p = seg.start_pos + 3; p <= seg.start_pos + 45 && p + 90 < seg.end_pos; p += 3) {
                        int cd = get_codon(s, p);
                        if (is_start(cd)) {
                            double r = raw_rbs_affinity(s, p);
                            if (r > best_rbs + 0.8) {
                                best_rbs = r;
                                best_spos = p;
                            }
                        }
                    }
                    c_sd_tot += 1.0;
                    if (best_rbs >= 1.5) c_sd_hits += 1.0;
                    int scd = get_codon(s, best_spos);
                    if (scd == CODON_ATG) c_atg += 1.0;
                    else if (scd == CODON_GTG) c_gtg += 1.0;
                    else if (scd == CODON_TTG) c_ttg += 1.0;
                }
            }

            for (int m = 0; m < num_m; ++m) {
                double w = 1.0;
                if (num_m > 1) {
                    double diff = std::abs(c.gc - models[m].gc);
                    if (diff > 0.09) continue;
                    w = std::exp(-(diff * diff) / (2.0 * 0.035 * 0.035));
                }
                for (int i = 0; i < 64; ++i) {
                    emp_cod[m][i] += w * c_cod[i];
                    emp_bg_cod[m][i] += w * c_bg_cod[i];
                }
                for (int i = 0; i < 4096; ++i) {
                    emp_hex[m][i] += w * c_hex[i];
                    emp_bg_hex[m][i] += w * c_bg_hex[i];
                }
                sd_pos_hits[m] += w * c_sd_hits;
                sd_pos_tot[m] += w * c_sd_tot;
                atg_cnt[m] += w * c_atg;
                gtg_cnt[m] += w * c_gtg;
                ttg_cnt[m] += w * c_ttg;
            }
        }

        for (int m = 0; m < num_m; ++m) {
            models[m].update_from_counts(emp_cod[m], emp_bg_cod[m], emp_hex[m], emp_bg_hex[m]);
            // Update TIS / RBS parameters from empirical SD enrichment
            double sd_frac = (sd_pos_tot[m] + 20.0 > 0) ? (sd_pos_hits[m] + 8.0) / (sd_pos_tot[m] + 20.0) : 0.4;
            models[m].rbs_weight = std::clamp(sd_frac * 1.45, 0.12, 1.35);
            models[m].rbs_baseline = -1.60 * sd_frac;
            double st_tot = atg_cnt[m] + gtg_cnt[m] + ttg_cnt[m] + 30.0;
            double p_atg = (atg_cnt[m] + 24.0) / st_tot;
            double p_gtg = (gtg_cnt[m] + 3.5) / st_tot;
            double p_ttg = (ttg_cnt[m] + 2.5) / st_tot;
            models[m].atg_prior = 1.60 + 0.8 * std::log(p_atg / 0.80);
            models[m].gtg_prior = -0.15 + 0.8 * std::log(p_gtg / 0.12);
            models[m].ttg_prior = -0.95 + 0.8 * std::log(p_ttg / 0.08);
        }
    }

    // Predict genes per contig in parallel
    std::vector<std::vector<CandidateGene>> contig_preds(contigs.size());
    #pragma omp parallel for schedule(dynamic)
    for (int ci = 0; ci < (int)contigs.size(); ++ci) {
        const auto& c = contigs[ci];
        int n = (int)c.fseq.size();
        if (n < 60) continue;
        const CodingModel& model = models[get_model_idx(c.gc)];

        // Precompute 1-based prefix sum of sense codon LLR across all 6 frames on this contig
        // for fast O(1) local 6-frame contrast queries
        std::vector<double> all6_pref(n + 1, 0.0);
        for (int pos = 0; pos < n; ++pos) {
            double v = 0.0;
            if (pos + 2 < n) {
                int cf = get_codon(c.fseq, pos);
                if (cf >= 0 && !model.stops.is_stop(cf)) v += (model.cod_llr[cf] - 0.035);
                int cr = get_codon(c.rseq, n - 3 - pos);
                if (cr >= 0 && !model.stops.is_stop(cr)) v += (model.cod_llr[cr] - 0.035);
            }
            all6_pref[pos + 1] = all6_pref[pos] + v;
        }

        std::vector<CandidateGene> cands;
        for (int strand = 0; strand < 2; ++strand) {
            const auto& s = (strand == 0) ? c.fseq : c.rseq;
            char st_char = (strand == 0) ? '+' : '-';

            // Precompute 0-based stop_end_pos (exclusive end of stop codon on s) of coding ORFs on this strand
            std::vector<double> up_stop_sc(n + 1, -1e9);
            for (int f = 0; f < 3; ++f) {
                int nc = (n - f) / 3;
                int first_st = 0;
                bool has_st = true;
                double cur_sc = 0.0;
                int p_cod = -1;
                for (int k = 0; k < nc; ++k) {
                    int cod = get_codon(s, f + k * 3);
                    if (model.stops.is_stop(cod)) {
                        int len_b = (k - first_st + 1) * 3;
                        if (has_st && len_b >= 90 && cur_sc > 3.0) {
                            int end_p = f + (k + 1) * 3;
                            if (end_p <= n) up_stop_sc[end_p] = std::max(up_stop_sc[end_p], cur_sc);
                        }
                        has_st = false;
                        cur_sc = 0.0;
                        p_cod = -1;
                    } else {
                        if (!has_st && is_start(cod)) {
                            first_st = k;
                            has_st = true;
                            cur_sc = 0.0;
                            p_cod = -1;
                        }
                        if (has_st && cod >= 0) {
                            cur_sc += (p_cod >= 0) ? model.hex_llr[(p_cod << 6) | cod] : model.cod_llr[cod];
                            p_cod = cod;
                        } else {
                            p_cod = -1;
                        }
                    }
                }
            }

            for (int frame = 0; frame < 3; ++frame) {
                int num_codons = (n - frame) / 3;
                if (num_codons < 20) continue;

                std::vector<double> pref(num_codons + 1, 0.0);
                std::vector<double> cod_only_pref(num_codons + 1, 0.0);
                int prev_cod = -1;
                for (int k = 0; k < num_codons; ++k) {
                    int cod = get_codon(s, frame + k * 3);
                    double val = 0.0;
                    double cval = 0.0;
                    if (cod >= 0 && !model.stops.is_stop(cod)) {
                        val = (prev_cod >= 0) ? model.hex_llr[(prev_cod << 6) | cod] : model.cod_llr[cod];
                        cval = model.cod_llr[cod];
                        prev_cod = cod;
                    } else {
                        prev_cod = -1;
                    }
                    pref[k + 1] = pref[k] + val;
                    cod_only_pref[k + 1] = cod_only_pref[k] + cval;
                }

                std::vector<int> starts;
                int orf_begin_k = 0;

                auto eval_orf = [&](int stop_k, bool is_3p_open) {
                    int stop_end_pos = is_3p_open ? (frame + stop_k * 3) : (frame + (stop_k + 1) * 3);
                    std::vector<CandidateGene> orf_cands;

                    auto compute_adj_cscore = [&](int start_k, bool is_5p_edge) -> double {
                        int c_start_k = is_5p_edge ? start_k : std::min(stop_k, start_k + 1);
                        double raw_c = pref[stop_k] - pref[c_start_k];
                        int start_0 = frame + start_k * 3;
                        int l1 = (strand == 0) ? (start_0 + 1) : (n - stop_end_pos + 1);
                        int r1 = (strand == 0) ? stop_end_pos : (n - start_0);
                        double self_cod = cod_only_pref[stop_k] - cod_only_pref[start_k];
                        double all6 = all6_pref[r1] - all6_pref[l1 - 1];
                        double other5_mean = (all6 - self_cod) / 5.0;
                        double rel_contrast = (self_cod - other5_mean);
                        return 0.78 * raw_c + 0.22 * rel_contrast;
                    };

                    int full_5p_len = is_3p_open ? (stop_k * 3) : ((stop_k + 1) * 3);
                    double ref_cscore = 0.0;
                    int ref_first_k = -1;
                    if (orf_begin_k == 0 && full_5p_len >= 90) {
                        ref_first_k = 0;
                        ref_cscore = compute_adj_cscore(0, true);
                        double pen_5p = is_3p_open ? -1.5 : -1.0;
                        double tscore = ref_cscore + pen_5p;
                        int left_1 = (strand == 0) ? (frame + 1) : (n - stop_end_pos + 1);
                        int right_1 = (strand == 0) ? stop_end_pos : (n - frame);
                        int skey = (strand == 0) ? right_1 : left_1;
                        orf_cands.push_back({ci, left_1, right_1, st_char, skey, true, is_3p_open, ref_cscore, pen_5p, tscore});
                    } else if (!starts.empty()) {
                        ref_first_k = starts[0];
                        ref_cscore = compute_adj_cscore(starts[0], false);
                    }

                    int first_internal_k = starts.empty() ? -1 : starts[0];
                    int acopl_ref_k = first_internal_k;
                    if (!starts.empty()) {
                        int earliest_pos = frame + starts[0] * 3;
                        int latest_check = std::min(n, stop_end_pos - 90);
                        int best_up_end = -1;
                        for (int p = std::max(0, earliest_pos + 15); p <= latest_check; ++p) {
                            if (up_stop_sc[p] >= 8.0) best_up_end = p;
                        }
                        if (best_up_end > 0) {
                            for (int sk_cand : starts) {
                                if (frame + sk_cand * 3 >= best_up_end - 15) {
                                    acopl_ref_k = sk_cand;
                                    break;
                                }
                            }
                        }
                    }
                    double first_internal_cscore = (first_internal_k >= 0) ? compute_adj_cscore(first_internal_k, false) : 0.0;
                    double acopl_ref_cscore = (acopl_ref_k >= 0) ? compute_adj_cscore(acopl_ref_k, false) : 0.0;
                    double p_stop_bg = 0.0;
                    for (int c_idx = 0; c_idx < 64; ++c_idx) {
                        if (model.stops.is_stop(c_idx)) p_stop_bg += model.bg_prob[c_idx];
                    }

                    for (size_t idx = 0; idx < starts.size(); ++idx) {
                        int sk = starts[idx];
                        int len_nt = (is_3p_open ? (stop_k - sk) : (stop_k - sk + 1)) * 3;
                        if (len_nt < 90) continue;
                        int spos = frame + sk * 3;
                        int scod = get_codon(s, spos);
                        double rbs_raw = raw_rbs_affinity(s, spos);
                        double tis = model.score_tis(s, spos, scod) - (is_3p_open ? 1.0 : 0.0);
                        double raw_sk_cscore = compute_adj_cscore(sk, false);

                        // Check translational coupling with an upstream coding stop at spos
                        double cpl_bonus = 0.0;
                        if ((spos + 4 <= n && up_stop_sc[spos + 4] > 3.0) || (spos + 1 <= n && up_stop_sc[spos + 1] > 3.0)) {
                            cpl_bonus = (rbs_raw == 0.0) ? (0.95 - 0.50 * model.rbs_baseline) : 0.85;
                        } else {
                            for (int ep = std::max(0, spos - 18); ep <= std::min(n, spos + 14); ++ep) {
                                if (up_stop_sc[ep] > 6.0) { cpl_bonus = 0.35; break; }
                            }
                        }
                        tis += cpl_bonus;

                        int ref_k_use = (sk >= acopl_ref_k) ? acopl_ref_k : first_internal_k;
                        double ref_sc_use = (sk >= acopl_ref_k) ? acopl_ref_cscore : first_internal_cscore;
                        double eff_cscore = raw_sk_cscore;
                        if (sk > ref_k_use && ref_k_use >= 0) {
                            double delta_up = ref_sc_use - raw_sk_cscore;
                            int step_codons = sk - ref_k_use;
                            int ref_cod = get_codon(s, frame + ref_k_use * 3);
                            double ref_rbs = raw_rbs_affinity(s, frame + ref_k_use * 3);
                            bool strong_downstream_signal = (step_codons <= 30) && (
                                (model.rbs_weight * rbs_raw >= 1.1 && rbs_raw > ref_rbs + 1.0) ||
                                (ref_cod == CODON_TTG && scod == CODON_ATG && ref_rbs == 0.0)
                            );
                            if (delta_up >= 0.0) {
                                double up_pen = strong_downstream_signal ? 0.10 : 0.50;
                                eff_cscore = raw_sk_cscore - up_pen * delta_up;
                            } else {
                                if (step_codons <= 4) {
                                    double cap = strong_downstream_signal ? 0.8 : 1.8;
                                    eff_cscore = raw_sk_cscore - std::min(cap, -delta_up);
                                } else {
                                    eff_cscore = raw_sk_cscore - std::min(1.4, 0.45 * (-delta_up));
                                }
                            }
                        }
                        if (orf_begin_k == 0 && ref_first_k == 0 && sk > 0) {
                            double edge_delta = pref[sk] - pref[0];
                            if (edge_delta > 2.5) {
                                eff_cscore -= 0.45 * edge_delta;
                            }
                        }

                        // Length / stop-avoidance log-prior
                        double len_prior = 0.0;
                        if (len_nt < 195) {
                            double pen = 2.3 * std::pow((195.0 - len_nt) / 105.0, 1.4);
                            if (model.rbs_weight * rbs_raw >= 1.8) pen *= 0.35;
                            len_prior = -pen;
                        } else if (len_nt > 270 && !is_3p_open) {
                            len_prior = 0.45 * ((len_nt - 270.0) / 3.0) * p_stop_bg;
                        }

                        // Tandem start tie-breaker: if immediately preceded by another start 1..3 codons earlier
                        if (idx > 0 && (sk - starts[idx - 1]) <= 3) {
                            tis -= 0.35;
                        }

                        double win_adj = 0.0;
                        if (tis >= 2.0) {
                            int start_0_w = spos;
                            int l1_w = (strand == 0) ? (start_0_w + 1) : (n - stop_end_pos + 1);
                            int r1_w = (strand == 0) ? stop_end_pos : (n - start_0_w);
                            double all6_w = all6_pref[r1_w] - all6_pref[l1_w - 1];
                            double exp_all6_w = (all6_pref[n] / (double)n) * (r1_w - l1_w + 1);
                            double delta_win = (all6_w - exp_all6_w) / 6.0;
                            if (delta_win < 0.0 && raw_sk_cscore > -4.0) {
                                win_adj = std::min(3.5, -0.85 * delta_win);
                            }
                        }
                        double tscore = eff_cscore + tis + len_prior + win_adj;
                        int start_0 = spos;
                        int left_1 = (strand == 0) ? (start_0 + 1) : (n - stop_end_pos + 1);
                        int right_1 = (strand == 0) ? stop_end_pos : (n - start_0);
                        int skey = (strand == 0) ? right_1 : left_1;
                        orf_cands.push_back({ci, left_1, right_1, st_char, skey, false, is_3p_open, eff_cscore, tis, tscore});
                    }

                    if (orf_cands.empty()) return;
                    std::sort(orf_cands.begin(), orf_cands.end(), [](const CandidateGene& a, const CandidateGene& b) {
                        return a.total_score > b.total_score;
                    });

                    auto get_min_th = [&](const CandidateGene& g) {
                        if (g.partial_3p) return 2.2;
                        return (g.start_score >= 2.0) ? 0.5 : 2.2;
                    };
                    if (orf_cands[0].total_score <= get_min_th(orf_cands[0])) return;

                    // Keep top K=3 distinct starts per stop codon for DP overlap resolution
                    int kept = 0;
                    for (const auto& cg : orf_cands) {
                        if (cg.total_score <= get_min_th(cg)) break;
                        if (cg.total_score < orf_cands[0].total_score - 12.0) break;
                        cands.push_back(cg);
                        if (++kept >= 3) break;
                    }
                };

                for (int k = 0; k < num_codons; ++k) {
                    int pos = frame + k * 3;
                    int cod = get_codon(s, pos);
                    if (model.stops.is_stop(cod)) {
                        eval_orf(k, false);
                        starts.clear();
                        orf_begin_k = k + 1;
                    } else if (is_start(cod)) {
                        starts.push_back(k);
                    }
                }
                if (orf_begin_k < num_codons) {
                    eval_orf(num_codons, true);
                }
            }
        }

        if (cands.empty()) continue;
        std::sort(cands.begin(), cands.end(), [](const CandidateGene& a, const CandidateGene& b) {
            if (a.right != b.right) return a.right < b.right;
            return a.left < b.left;
        });

        constexpr double GENE_ENTRY_COST = 3.75;
        int m = (int)cands.size();
        std::vector<double> dp(m, -1e18);
        std::vector<int> parent(m, -1);
        int best_end_idx = -1;
        double best_dp_val = 0.0;

        for (int i = 0; i < m; ++i) {
            double entry_cost = cands[i].partial_3p ? 2.8 : GENE_ENTRY_COST;
            double node_val = cands[i].total_score - entry_cost;
            dp[i] = node_val;
            for (int j = i - 1; j >= 0; --j) {
                if (cands[i].left - cands[j].right > 15000) break;
                // Do not chain two candidates for the same stop codon
                if (cands[i].strand == cands[j].strand && cands[i].stop_key == cands[j].stop_key) continue;
                int p1 = parent[j];
                if (p1 != -1 && cands[i].strand == cands[p1].strand && cands[i].stop_key == cands[p1].stop_key) continue;

                int ov = cands[j].right - cands[i].left + 1;
                bool same_strand = (cands[i].strand == cands[j].strand);
                bool convergent = (!same_strand && cands[j].strand == '+' && cands[i].strand == '-');
                int max_ov = same_strand ? 180 : (convergent ? 135 : 90);
                if (ov > max_ov) continue;
                double pen = 0.0;
                bool strong_neighbor = (std::max(cands[i].coding_score, cands[j].coding_score) >= 8.0);
                if (ov > 0) {
                    if (same_strand && (ov == 1 || ov == 4)) {
                        pen = (strong_neighbor && (cands[i].start_score >= 2.0 || cands[j].start_score >= 2.0)) ? -1.65 : -1.35;
                    } else if (same_strand && ov <= 15) {
                        pen = (strong_neighbor && cands[i].start_score >= 2.0) ? -1.85 : -0.40;
                    } else if (same_strand) {
                        double rate = (strong_neighbor && ov <= 35 && (cands[i].start_score >= 2.5 || cands[j].start_score >= 2.5)) ? 0.02 : 0.06;
                        pen = (ov <= 60) ? (rate * ov) : (3.6 + 0.12 * (ov - 60));
                    } else if (convergent) {
                        pen = (ov <= 35) ? (0.07 * ov) : (2.45 + 0.14 * (ov - 35));
                    } else {
                        pen = 0.14 * ov + 0.8;
                    }
                } else {
                    int dist = -ov;
                    if (same_strand && dist <= 25) {
                        pen = -0.70; // tight same-strand operon gap
                    } else if (same_strand && dist <= 75) {
                        pen = -0.35; // moderate same-strand operon gap
                    }
                }
                double cand_dp = dp[j] + node_val - pen;
                if (cand_dp > dp[i]) {
                    dp[i] = cand_dp;
                    parent[i] = j;
                }
            }
            if (dp[i] > best_dp_val) {
                best_dp_val = dp[i];
                best_end_idx = i;
            }
        }

        std::vector<CandidateGene> chosen;
        std::unordered_set<uint64_t> seen_stops;
        int cur = best_end_idx;
        while (cur != -1) {
            if (!cands[cur].partial_3p) {
                uint64_t key = ((uint64_t)(cands[cur].strand == '+' ? 1 : 2) << 32) | (uint32_t)cands[cur].stop_key;
                if (seen_stops.insert(key).second) {
                    chosen.push_back(cands[cur]);
                }
            }
            cur = parent[cur];
        }
        std::reverse(chosen.begin(), chosen.end());
        contig_preds[ci] = std::move(chosen);
    }

    std::ofstream out(out_path);
    out << "##gff-version 3\n";
    int gene_id = 0;
    for (int ci = 0; ci < (int)contigs.size(); ++ci) {
        for (const auto& g : contig_preds[ci]) {
            gene_id++;
            out << contigs[ci].name << "\tOrfPulse\tCDS\t" << g.left << "\t" << g.right << "\t"
                << std::fixed << std::setprecision(2) << g.total_score << "\t"
                << g.strand << "\t0\tID=cds" << gene_id << "\n";
        }
    }
    return 0;
}
