#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <vector>
#include <zlib.h>

constexpr unsigned NON_SNP = 1U << 16;
constexpr unsigned COMMON = 1U << 17;
constexpr unsigned ROUNDING_TIE = 1U << 18;

using Fields = std::vector<std::string_view>;

void split(std::string_view text, char separator, Fields &fields) {
    fields.clear();
    while (true) {
        auto i = text.find(separator);
        fields.push_back(text.substr(0, i));
        if (i == std::string_view::npos) return;
        text.remove_prefix(i + 1);
    }
}

int integer(std::string_view field) {
    int value = 0;
    auto result = std::from_chars(field.data(), field.data() + field.size(), value);
    if (result.ec != std::errc{} || result.ptr != field.data() + field.size()) return -1;
    return value;
}

int chromosome(std::string_view label) {
    if (label.substr(0, 3) == "chr") label.remove_prefix(3);
    return integer(label);
}

int base(std::string_view field) {
    if (field.size() != 1) return -1;
    auto index = std::string_view("ACGT").find(field[0]);
    return index == std::string_view::npos ? -1 : static_cast<int>(index);
}

double frequency(std::string_view field) {
    char *end = nullptr;
    double value = std::strtod(field.data(), &end);
    if (end != field.data() + field.size() || !std::isfinite(value) || value < 0 || value > 1)
        throw std::runtime_error("Invalid allele frequency: " + std::string(field));
    return std::min(value, 1 - value);
}

int main(int argc, char **argv) try {
    if (argc != 5) throw std::runtime_error("Usage: tissue_sites SPECIES CHROMOSOMES CHROMOSOME_OR_0 OUTPUT_DIR");
    std::string species = argv[1];
    bool human = species == "human", pig = species == "pig";
    int nchrom = integer(argv[2]), selected = integer(argv[3]);
    if (nchrom < 1 || selected < 0 || selected > nchrom || (!human && !pig && species != "cattle"))
        throw std::runtime_error("Invalid species or chromosome arguments");
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::string line;
    if (!std::getline(std::cin, line)) throw std::runtime_error("Missing header");
    if (!line.empty() && line.back() == '\r') line.pop_back();
    Fields columns, fields, id;
    split(line, '\t', columns);
    auto column = [&](std::string_view name) {
        auto at = std::find(columns.begin(), columns.end(), name);
        if (at == columns.end()) throw std::runtime_error("Missing column: " + std::string(name));
        return at - columns.begin();
    };
    auto chrom_col = human ? column("chromosome") : column("variant_id");
    auto pos_col = human ? column("position") : 0;
    auto ref_col = human ? column("ref") : 0;
    auto alt_col = human ? column("alt") : 0;
    auto af_col = column(human ? "maf" : "af");
    auto ac_col = human ? column("ac") : pig ? column("ma_count") : 0;
    auto an_col = human ? column("an") : 0;
    std::vector<std::unordered_map<int, unsigned>> sites(nchrom + 1);
    uint64_t visited = 0, near = 0, ties = 0, round_changes = 0, pig_reconstructed = 0;
    const bool prefix_pilot = selected && (human || pig);
    bool passed_pilot_chromosome = false;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        if (line.back() == '\r') line.pop_back();
        split(line, '\t', fields);
        if (fields.size() != columns.size()) throw std::runtime_error("Ragged association row");
        if (!human) {
            split(fields[chrom_col], '_', id);
            if (id.size() != 4) throw std::runtime_error("Invalid livestock variant ID: " + std::string(fields[chrom_col]));
        }
        int chrom = chromosome(human ? fields[chrom_col] : id[0]);
        if (prefix_pilot && chrom != selected) {
            if (!visited) throw std::runtime_error("Pilot chromosome is not the first chromosome");
            passed_pilot_chromosome = true;
            break;
        }
        if (chrom < 1 || chrom > nchrom || (selected && chrom != selected)) continue;
        int pos = integer(human ? fields[pos_col] : id[1]);
        if (pos <= 0) throw std::runtime_error("Invalid variant position");
        // Cattle reports chr_pos_alt_ref. Pig reports chr_pos_ref_alt.
        int ref = base(human ? fields[ref_col] : id[pig ? 2 : 3]);
        int alt = base(human ? fields[alt_col] : id[pig ? 3 : 2]);
        auto &flags = sites[chrom][pos - 1];
        ++visited;
        if (ref < 0 || alt < 0 || alt == ref) {
            flags |= NON_SNP;
            continue;
        }
        flags |= 1U << (4 * ref + alt);
        if (fields[af_col] == "NA" || fields[af_col] == ".") continue;
        const double maf = frequency(fields[af_col]);
        // Tolerance protects exactly 5% after folding an alternate frequency of 95%.
        const bool reported_common = maf > 0.05 + 1e-12;
        const bool near_threshold = std::abs(maf - 0.05) <= 0.00051;
        bool common = reported_common;
        bool tie = std::abs(maf - 0.05) <= 1e-12;
        if (human) {
            int an = integer(fields[an_col]), ac = integer(fields[ac_col]);
            // Some GTEx imports leave AN undefined for rows with both MAF and AC equal to zero.
            if (!(maf == 0 && ac == 0 && fields[an_col] == "NaN")) {
                if (an <= 0 || ac < 0 || ac > an)
                    throw std::runtime_error("Invalid GTEx ac/an at chr" + std::to_string(chrom) + ":" +
                                             std::to_string(pos) + " (" + std::string(fields[ac_col]) + "/" +
                                             std::string(fields[an_col]) + ")");
                int mac = std::min(ac, an - ac);
                common = 20LL * mac > an;
                tie = 20LL * mac == an;
            }
        } else if (pig && near_threshold) {
            // Around 5%, an eight-digit frequency and MAC identify the diploid
            // denominator if exactly one nearby even integer agrees with AF.
            int mac = integer(fields[ac_col]);
            if (mac <= 0) throw std::runtime_error("Invalid PigGTEx minor allele count near cutoff");
            int an = 2 * std::lround(mac / (2 * maf));
            const double tolerance = 1e-7;
            auto compatible = [&](int n) { return n > 0 && std::abs(double(mac) / n - maf) <= tolerance; };
            if (!compatible(an) || compatible(an - 2) || compatible(an + 2))
                throw std::runtime_error("Cannot reconstruct a unique PigGTEx allele number near 5%");
            ++pig_reconstructed;
            common = 20LL * mac > an;
            tie = 20LL * mac == an;
        }
        near += near_threshold;
        round_changes += common != reported_common;
        ties += tie;
        if (common) flags |= COMMON;
        if (tie) flags |= ROUNDING_TIE;
    }
    if (prefix_pilot && !passed_pilot_chromosome) throw std::runtime_error("Pilot archive prefix ends before the next chromosome");
    if (visited == 0) throw std::runtime_error("No autosomal associations read");
    for (int chrom = 1; chrom <= nchrom; ++chrom) {
        if (selected && chrom != selected) continue;
        auto &chrom_sites = sites[chrom];
        if (chrom_sites.empty()) throw std::runtime_error("Missing chromosome " + std::to_string(chrom));
        std::vector<std::pair<int, unsigned>> sorted(chrom_sites.begin(), chrom_sites.end());
        std::sort(sorted.begin(), sorted.end());
        auto path = std::filesystem::path(argv[4]) / ("chr" + std::to_string(chrom) + ".tsv.gz");
        gzFile out = gzopen(path.c_str(), "wb1");
        if (!out) throw std::runtime_error("Cannot write " + path.string());
        for (auto [position, flags] : sorted) {
            if (gzprintf(out, "%d\t%u\n", position, flags) <= 0)
                throw std::runtime_error("Failed writing " + path.string());
        }
        if (gzclose(out) != Z_OK) throw std::runtime_error("Failed closing " + path.string());
    }
    std::cout << "association_rows\tnear_5_percent_rows\texact_or_reported_5_percent_rows\t"
                 "count_based_reclassifications\tpig_rows_with_reconstructed_an\n"
              << visited << '\t' << near << '\t' << ties << '\t' << round_changes << '\t' << pig_reconstructed << '\n';
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
