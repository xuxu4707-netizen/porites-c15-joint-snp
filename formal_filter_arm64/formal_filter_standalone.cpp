// Self-contained C++17 formal SNP filter for C15 Symbiodiniaceae cohort (ARM64 / x86_64 portable).
// Implements the exact frozen formal filter specification (Q30 / DP4 / A9 2x reference-covered median cap /
// AD complete & DP==sum(AD) / GT major allele >= 0.9 / MX=1 mask / low-depth 3 exploratory / no GT imputation).
//
// Compile on Oracle Cloud A1 (ARM64) or x86_64:
//   g++ -O3 -std=c++17 formal_filter_standalone.cpp -o formal_filter
//
// Usage:
//   bcftools view -Ov --no-version merged.stageC_recounted.vcf.gz \
//     | ./formal_filter <samples.order.txt> <work_dir> <expected_records_or_0>
//
// If expected_records > 0, exact record count match is enforced before exiting 0.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace fs = std::filesystem;

static constexpr int N = 12;
static constexpr int R = 10;

static const std::array<std::string, 4> DATASETS = {
    "A9_mac1.all12",
    "A9_mac2.all12",
    "A9_complete9_mac1.all12",
    "A9_complete9_mac2.all12",
};

static const std::array<const char*, R> REASONS = {
    "keep",
    "already_missing",
    "dp_missing",
    "dp_low",
    "dp_high",
    "mx_flagged",
    "ad_incomplete",
    "ad_zero",
    "dp_ad_mismatch",
    "gt_not_major_or_frac_lt_0.9",
};

struct Metric {
    uint64_t sites = 0;
    std::array<uint64_t, N> missing{};
    void add(const std::array<int, N>& gts) {
        ++sites;
        for (int i = 0; i < N; ++i) {
            if (gts[i] < 0) ++missing[i];
        }
    }
};

struct Cell {
    int gt = -1;            // -1 missing, 0 REF, 1 ALT
    bool dp_ok = false;
    int64_t dp = 0;
    bool mx_flagged = false;
    bool ad_ok = false;
    int64_t ad0 = 0;
    int64_t ad1 = 0;
};

static inline bool is_acgt(char c) {
    return c == 'A' || c == 'C' || c == 'G' || c == 'T' ||
           c == 'a' || c == 'c' || c == 'g' || c == 't';
}

static inline char upper_char(char c) {
    return (c >= 'a' && c <= 'z') ? static_cast<char>(c - 'a' + 'A') : c;
}

static std::vector<std::string_view> split_sv(std::string_view s, char delim) {
    std::vector<std::string_view> out;
    size_t start = 0;
    while (true) {
        size_t pos = s.find(delim, start);
        if (pos == std::string_view::npos) {
            out.push_back(s.substr(start));
            break;
        }
        out.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

static bool parse_nonneg_int(std::string_view sv, int64_t& out) {
    if (sv.empty()) return false;
    int64_t val = 0;
    for (char c : sv) {
        if (c < '0' || c > '9') return false;
        if (val > 900000000000000000LL) return false;
        val = val * 10 + (c - '0');
    }
    out = val;
    return true;
}

static Cell parse_cell_fields(std::string_view gt_sv, std::string_view dp_sv,
                              std::string_view ad_sv, std::string_view mx_sv,
                              int n_alleles) {
    Cell c;
    if (gt_sv == "." || gt_sv.empty()) {
        c.gt = -1;
    } else if (gt_sv == "0") {
        c.gt = 0;
    } else if (gt_sv == "1") {
        c.gt = 1;
    } else {
        int64_t gti = -1;
        if (!parse_nonneg_int(gt_sv, gti) || gti >= n_alleles) {
            throw std::runtime_error("non-haploid or out-of-range GT: " + std::string(gt_sv));
        }
        c.gt = static_cast<int>(gti);
    }

    if (dp_sv != "." && !dp_sv.empty()) {
        int64_t dpv = 0;
        if (parse_nonneg_int(dp_sv, dpv)) {
            c.dp_ok = true;
            c.dp = dpv;
        }
    }

    c.mx_flagged = (mx_sv == "1");

    if (ad_sv != "." && !ad_sv.empty()) {
        auto parts = split_sv(ad_sv, ',');
        if (static_cast<int>(parts.size()) == n_alleles && n_alleles == 2) {
            int64_t a0 = 0, a1 = 0;
            if (parse_nonneg_int(parts[0], a0) && parse_nonneg_int(parts[1], a1)) {
                c.ad_ok = true;
                c.ad0 = a0;
                c.ad1 = a1;
            }
        }
    }
    return c;
}

static int reason_for_cell(const Cell& c, bool is_normal_a9, int median_dp) {
    if (c.gt < 0) return 1;  // already_missing
    if (c.gt > 1) throw std::runtime_error("biallelic filter received GT > 1");
    if (!c.dp_ok) return 2;  // dp_missing
    const int64_t lo = is_normal_a9 ? 4 : 1;
    if (c.dp < lo) return 3;  // dp_low
    if (is_normal_a9 && c.dp > static_cast<int64_t>(median_dp) * 2) return 4;  // dp_high
    if (c.mx_flagged) return 5;  // mx_flagged
    if (!c.ad_ok) return 6;  // ad_incomplete
    const int64_t ad_sum = c.ad0 + c.ad1;
    if (ad_sum <= 0) return 7;  // ad_zero
    if (c.dp != ad_sum) return 8;  // dp_ad_mismatch
    const int64_t called_ad = (c.gt == 0) ? c.ad0 : c.ad1;
    const int64_t other_ad = (c.gt == 0) ? c.ad1 : c.ad0;
    // Exact integer test for major allele and fraction >= 0.9 (9/10).
    if (called_ad < other_ad || called_ad * 10 < ad_sum * 9) return 9;
    return 0;  // keep
}

static std::ofstream open_out(const fs::path& p) {
    std::ofstream f(p, std::ios::out | std::ios::binary | std::ios::trunc);
    if (!f) throw std::runtime_error("failed to open output: " + p.string());
    return f;
}

static void write_progress(const fs::path& root, uint64_t sites, double elapsed_s, bool done) {
    std::ofstream pf(root / "progress.tsv", std::ios::out | std::ios::binary | std::ios::trunc);
    pf << "sites\telapsed_seconds\tdone\n"
       << sites << '\t' << std::fixed << std::setprecision(3) << elapsed_s << '\t'
       << (done ? 1 : 0) << '\n';
}

static int formal_run(int argc, char** argv) {
    if (argc != 4) {
        throw std::runtime_error("usage: formal_filter SAMPLES WORK_DIR EXPECTED_RECORDS_OR_0");
    }
    fs::path root(argv[2]);
    if (!fs::create_directory(root)) {
        throw std::runtime_error("work directory already exists or parent missing: " + root.string());
    }
    const uint64_t expected_records = std::stoull(argv[3]);
    auto start = std::chrono::steady_clock::now();

    std::ifstream sf(argv[1]);
    if (!sf) throw std::runtime_error("cannot open samples file: " + std::string(argv[1]));
    std::vector<std::string> names;
    std::string line;
    while (std::getline(sf, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty()) names.push_back(line);
    }
    if (static_cast<int>(names.size()) != N) {
        throw std::runtime_error("expected exactly 12 samples in samples file");
    }
    const std::map<std::string, int> frozen_medians = {
        {"JHP-2", 7}, {"JHP-4", 9}, {"JHP-5", 9},
        {"JHPT8-2", 9}, {"JHPT8-4", 10}, {"JYP-1", 7},
        {"JYPT12-3", 10}, {"JYPT12-4", 7}, {"JYPT12-5", 8},
    };
    std::array<bool, N> normal{};
    std::array<int, N> median{};
    std::vector<std::string> uniq = names;
    std::sort(uniq.begin(), uniq.end());
    if (std::adjacent_find(uniq.begin(), uniq.end()) != uniq.end()) {
        throw std::runtime_error("duplicate sample in samples file");
    }
    for (int i = 0; i < N; ++i) {
        auto it = frozen_medians.find(names[i]);
        if (it != frozen_medians.end()) {
            normal[i] = true;
            median[i] = it->second;
        } else if (names[i] == "JYP-2" || names[i] == "JYP-4" || names[i] == "JHPT8-3") {
            normal[i] = false;
            median[i] = 0;
        } else {
            throw std::runtime_error("unexpected sample: " + names[i]);
        }
    }

    std::array<std::ofstream, 4> vcfs;
    for (int j = 0; j < 4; ++j) vcfs[j] = open_out(root / (DATASETS[j] + ".vcf"));
    auto source = open_out(root / "selected_source.vcf");
    std::map<std::string, Metric> metrics;
    std::array<std::array<uint64_t, R>, N> reasons{};
    bool saw_header = false;

    while (std::getline(std::cin, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.rfind("##", 0) == 0) {
            if (line.rfind("##FORMAT=<ID=C15FT,", 0) == 0 || line.rfind("##INFO=<ID=C15_A9_", 0) == 0) {
                throw std::runtime_error("formal tags already present in input VCF");
            }
            bool stale_cohort = false;
            for (const char* tag : {"AC", "AN", "AF", "NS", "F_MISSING"}) {
                if (line.rfind(std::string("##INFO=<ID=") + tag + ",", 0) == 0) {
                    stale_cohort = true;
                    break;
                }
            }
            if (!stale_cohort) {
                for (auto& v : vcfs) v << line << '\n';
            }
            source << line << '\n';
            continue;
        }
        if (line.rfind("#CHROM\t", 0) == 0) {
            if (saw_header) throw std::runtime_error("duplicate #CHROM header");
            auto f = split_sv(line, '\t');
            if (static_cast<int>(f.size()) != 9 + N) throw std::runtime_error("header column count != 21");
            for (int i = 0; i < N; ++i) {
                if (f[9 + i] != names[i]) {
                    throw std::runtime_error("sample order mismatch at index " + std::to_string(i));
                }
            }
            for (auto& v : vcfs) {
                v << "##C15FormalFilter=20261117_Q30_DP4_CAP2_AD0.9_MX1_A9MISS1_LOW3_EXPLORATORY\n"
                  << "##FORMAT=<ID=C15FT,Number=1,Type=String,Description=\"C15 genotype filter first-hit reason; keep means retained called GT\">\n"
                  << "##INFO=<ID=C15_A9_AN,Number=1,Type=Integer,Description=\"Called haploid alleles in A9 after GT masking\">\n"
                  << "##INFO=<ID=C15_A9_AC,Number=1,Type=Integer,Description=\"ALT allele count in A9 after GT masking\">\n"
                  << "##INFO=<ID=C15_A9_MAC,Number=1,Type=Integer,Description=\"Minor allele count in A9 after GT masking\">\n"
                  << "##INFO=<ID=C15_A9_NMISS,Number=1,Type=Integer,Description=\"Missing GT count in A9 after GT masking\">\n"
                  << line << '\n';
            }
            source << line << '\n';
            saw_header = true;
            continue;
        }
        if (!saw_header || line.empty() || line[0] == '#') {
            throw std::runtime_error("invalid body or misplaced header line");
        }
        auto f = split_sv(line, '\t');
        if (static_cast<int>(f.size()) != 9 + N) throw std::runtime_error("body column count != 21");
        auto keys = split_sv(f[8], ':');
        std::map<std::string, int> idx;
        for (int k = 0; k < static_cast<int>(keys.size()); ++k) {
            if (!idx.emplace(std::string(keys[k]), k).second) {
                throw std::runtime_error("duplicate FORMAT key");
            }
        }
        for (const char* req : {"GT", "DP", "AD", "MX"}) {
            if (!idx.count(req)) throw std::runtime_error(std::string("required FORMAT missing: ") + req);
        }
        const int idx_gt = idx.at("GT");
        const int idx_dp = idx.at("DP");
        const int idx_ad = idx.at("AD");
        const int idx_mx = idx.at("MX");

        const int n_alleles = 1 + static_cast<int>(split_sv(f[4], ',').size());
        std::array<std::vector<std::string_view>, N> values;
        std::array<Cell, N> cells;
        std::array<int, N> original{}, masked{}, reason{};
        for (int i = 0; i < N; ++i) {
            values[i] = split_sv(f[9 + i], ':');
            if (values[i].size() > keys.size()) throw std::runtime_error("sample FORMAT width exceeds keys");
            while (values[i].size() < keys.size()) values[i].push_back(".");
            cells[i] = parse_cell_fields(
                values[i][idx_gt], values[i][idx_dp], values[i][idx_ad], values[i][idx_mx], n_alleles);
            original[i] = cells[i].gt;
        }
        metrics["repair_input"].add(original);
        if (metrics["repair_input"].sites % 500000 == 0) {
            write_progress(
                root, metrics["repair_input"].sites,
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(),
                false);
        }

        // Biallelic ACGT SNP only
        if (f[3].size() != 1 || f[4].size() != 1 || !is_acgt(f[3][0]) || !is_acgt(f[4][0]) ||
            upper_char(f[3][0]) == upper_char(f[4][0])) {
            continue;
        }
        metrics["biallelic_snp"].add(original);

        // QUAL >= 30 (missing fails)
        if (f[5] == ".") continue;
        size_t used = 0;
        std::string qstr(f[5]);
        double qual = std::stod(qstr, &used);
        if (used != qstr.size() || !std::isfinite(qual) || qual < 0.0) {
            throw std::runtime_error("invalid QUAL: " + qstr);
        }
        if (qual < 30.0) continue;
        metrics["qual_before_mask"].add(original);

        int an = 0, ac = 0;
        for (int i = 0; i < N; ++i) {
            reason[i] = reason_for_cell(cells[i], normal[i], median[i]);
            ++reasons[i][reason[i]];
            masked[i] = (reason[i] == 0) ? original[i] : -1;
            if (normal[i] && masked[i] >= 0) {
                ++an;
                ac += masked[i];
            }
        }
        metrics["after_mask"].add(masked);
        const int missing = 9 - an;
        const int mac = std::min(ac, an - ac);
        if (missing > 1) continue;
        metrics["a9_missing_pass"].add(masked);
        if (missing == 0) metrics["complete9_pass"].add(masked);

        std::array<bool, 4> selected = {
            mac >= 1,
            mac >= 2,
            missing == 0 && mac >= 1,
            missing == 0 && mac >= 2,
        };
        if (!selected[0]) continue;
        source << line << '\n';

        std::string info;
        for (auto tag : split_sv(f[7], ';')) {
            auto eq = tag.find('=');
            auto id = tag.substr(0, eq);
            if (id == "AC" || id == "AN" || id == "AF" || id == "NS" || id == "F_MISSING" || id == "." || id.empty()) {
                continue;
            }
            if (!info.empty()) info += ';';
            info.append(tag.data(), tag.size());
        }
        if (!info.empty()) info += ';';
        info += "C15_A9_AN=" + std::to_string(an) +
                ";C15_A9_AC=" + std::to_string(ac) +
                ";C15_A9_MAC=" + std::to_string(mac) +
                ";C15_A9_NMISS=" + std::to_string(missing);

        std::ostringstream row;
        for (int k = 0; k < 7; ++k) row << f[k] << '\t';
        row << info << '\t' << f[8] << ":C15FT";
        for (int i = 0; i < N; ++i) {
            row << '\t';
            for (int k = 0; k < static_cast<int>(keys.size()); ++k) {
                if (k) row << ':';
                if (k == idx_gt && masked[i] < 0) row << '.';
                else row << values[i][k];
            }
            row << ':' << REASONS[reason[i]];
        }
        row << '\n';
        const std::string row_str = row.str();
        for (int j = 0; j < 4; ++j) {
            if (selected[j]) {
                metrics[DATASETS[j]].add(masked);
                vcfs[j] << row_str;
            }
        }
    }

    if (!saw_header || !std::cin.eof()) {
        throw std::runtime_error("incomplete or empty VCF stream");
    }
    if (expected_records > 0 && metrics["repair_input"].sites != expected_records) {
        throw std::runtime_error(
            "record count mismatch: read " + std::to_string(metrics["repair_input"].sites) +
            " expected " + std::to_string(expected_records));
    }

    for (auto& v : vcfs) v.close();
    source.close();

    auto count_f = open_out(root / "step_counts.tsv");
    auto rates_f = open_out(root / "sample_missingness.tsv");
    auto rs_f = open_out(root / "mask_reasons.tsv");
    count_f << "stage\tn_sites\n";
    rates_f << "stage\tsample\tgroup\tn_sites\tn_missing\tmissing_rate\n" << std::setprecision(12);
    for (const char* stage : {
             "repair_input", "biallelic_snp", "qual_before_mask", "after_mask",
             "a9_missing_pass", "complete9_pass",
             "A9_mac1.all12", "A9_mac2.all12",
             "A9_complete9_mac1.all12", "A9_complete9_mac2.all12"}) {
        const auto& m = metrics[stage];
        count_f << stage << '\t' << m.sites << '\n';
        for (int i = 0; i < N; ++i) {
            rates_f << stage << '\t' << names[i] << '\t'
                    << (normal[i] ? "A9" : "lowdepth_exploratory") << '\t'
                    << m.sites << '\t' << m.missing[i] << '\t';
            if (m.sites > 0) rates_f << static_cast<double>(m.missing[i]) / static_cast<double>(m.sites);
            else rates_f << "NA";
            rates_f << '\n';
        }
    }
    rs_f << "sample\tfirst_hit_reason\tcount\n";
    for (int i = 0; i < N; ++i) {
        for (int r = 0; r < R; ++r) {
            rs_f << names[i] << '\t' << REASONS[r] << '\t' << reasons[i][r] << '\n';
        }
    }
    write_progress(
        root, metrics["repair_input"].sites,
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(),
        true);
    std::cout << "FORMAL_SCAN_OK records=" << metrics["repair_input"].sites << '\n';
    return 0;
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        return formal_run(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "FORMAL_ERROR " << e.what() << '\n';
        return 1;
    }
}
