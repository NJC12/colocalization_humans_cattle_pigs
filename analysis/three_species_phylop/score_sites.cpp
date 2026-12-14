#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <zlib.h>

int main(int argc, char **argv) try {
    if (argc != 5) throw std::runtime_error("Usage: score_sites CHR POSITIONS TRACK_BED_GZ OUTPUT_TSV_GZ");
    std::string chromosome = argv[1];
    std::ifstream targets(argv[2]);
    int position = -1;
    if (!(targets >> position) || position < 0) throw std::runtime_error("Missing target positions");
    gzFile track = gzopen(argv[3], "rb");
    gzFile output = gzopen(argv[4], "wb1");
    if (!track || !output) throw std::runtime_error("Cannot open track or output");
    gzbuffer(track, 1 << 20);
    gzbuffer(output, 1 << 20);
    auto emit = [&](const char *value) {
        if (gzprintf(output, "%d\t%s\n", position, value) <= 0) throw std::runtime_error("Score output failed");
        int prior = position;
        if (!(targets >> position)) {
            if (!targets.eof()) throw std::runtime_error("Malformed target position");
            position = -1;
        } else if (position <= prior) {
            throw std::runtime_error("Target positions must be strictly increasing");
        }
    };
    char row[256];
    int previous_end = 0;
    while (position >= 0 && gzgets(track, row, sizeof(row))) {
        if (std::string_view(row, chromosome.size()) != chromosome || row[chromosome.size()] != '\t')
            throw std::runtime_error("Unexpected track chromosome");
        char *field = row + chromosome.size() + 1, *end_field = nullptr;
        long start = std::strtol(field, &end_field, 10);
        if (*end_field != '\t') throw std::runtime_error("Missing track start");
        long end = std::strtol(end_field + 1, &field, 10);
        if (*field != '\t' || start < previous_end || end <= start)
            throw std::runtime_error("Invalid or overlapping track interval");
        previous_end = end;
        while (position >= 0 && position < start) emit("NA");
        if (position < 0 || position >= end) continue;
        while (*++field && *field != '\t') {}
        if (*field != '\t') throw std::runtime_error("Missing fifth track column");
        const char *score = field + 1;
        double value = std::strtod(score, &end_field);
        if (end_field == score || (*end_field != '\n' && *end_field != '\r' && *end_field != '\0') || !std::isfinite(value))
            throw std::runtime_error("Invalid PhyloP score");
        *end_field = '\0';
        while (position >= 0 && position < end) emit(score);
    }
    int status = Z_OK;
    gzerror(track, &status);
    if (status != Z_OK && status != Z_STREAM_END) throw std::runtime_error("Failed reading PhyloP track");
    while (position >= 0) emit("NA");
    if (gzclose(track) != Z_OK || gzclose(output) != Z_OK) throw std::runtime_error("Failed closing PhyloP files");
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
