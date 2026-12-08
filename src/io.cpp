#include "io.h"

#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace sw {

namespace {

std::string trim(const std::string& value) {
    const auto first = value.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
        return {};
    }
    const auto last = value.find_last_not_of(" \t\r\n");
    return value.substr(first, last - first + 1);
}

}  // namespace

std::vector<Sequence> read_fasta(const std::string& path) {
    std::ifstream input(path);
    if (!input) {
        throw std::runtime_error("Ne mogu otvoriti FASTA fajl: " + path);
    }

    std::vector<Sequence> sequences;
    std::string line;
    while (std::getline(input, line)) {
        line = trim(line);
        if (line.empty()) {
            continue;
        }
        if (line.front() == '>') {
            sequences.push_back({trim(line.substr(1)), {}});
            if (sequences.back().name.empty()) {
                throw std::runtime_error("FASTA zaglavlje ne sadrži ime sekvence");
            }
            continue;
        }
        if (sequences.empty()) {
            throw std::runtime_error("FASTA sekvenca mora početi zaglavljem '>'");
        }
        for (const unsigned char ch : line) {
            if (!std::isspace(ch)) {
                sequences.back().bases.push_back(
                    static_cast<char>(std::toupper(ch)));
            }
        }
    }

    if (sequences.empty()) {
        throw std::runtime_error("FASTA fajl ne sadrži sekvence: " + path);
    }
    for (const auto& sequence : sequences) {
        if (sequence.bases.empty()) {
            throw std::runtime_error("Prazna sekvenca u FASTA fajlu: " + sequence.name);
        }
    }
    return sequences;
}

std::string csv_escape(const std::string& value) {
    if (value.find_first_of(",\"\n\r") == std::string::npos) {
        return value;
    }
    std::string escaped = "\"";
    for (const char ch : value) {
        if (ch == '\"') {
            escaped += "\"\"";
        } else {
            escaped += ch;
        }
    }
    escaped += '\"';
    return escaped;
}

void print_usage(std::ostream& out) {
    out << "Upotreba: sw_mapper --reference ref.fa --reads reads.fa [opcije]\n"
           "Opcije:\n"
           "  --mode auto|full|rolling|trace|wavefront|simd|simd-omp|simd-wavefront|batch   način poravnanja\n"
           "  --threads N                   broj radnika (0 = automatski)\n"
           "  --tile-rows N                 redovi po pločici (0 = automatski)\n"
           "  --tile-columns N              kolone po pločici, višekratnik 4 (0 = automatski)\n"
           "  --match N                    bodovi za podudaranje (default 2)\n"
           "  --mismatch N                 kazna za nepodudaranje (default -1)\n"
           "  --gap N                      linearna kazna za gap (default -2)\n"
           "  --help                       prikaz ove poruke\n";
}

namespace {

int parse_int(const std::string& value, const std::string& option) {
    std::size_t parsed = 0;
    int result = 0;
    try {
        result = std::stoi(value, &parsed);
    } catch (const std::exception&) {
        throw std::runtime_error("Neispravan broj za " + option + ": " + value);
    }
    if (parsed != value.size()) {
        throw std::runtime_error("Neispravan broj za " + option + ": " + value);
    }
    return result;
}

std::size_t parse_size(const std::string& value, const std::string& option) {
    std::size_t parsed = 0;
    unsigned long long result = 0;
    try {
        if (value.empty() || value.front() == '-') {
            throw std::invalid_argument("negative or empty size");
        }
        result = std::stoull(value, &parsed);
    } catch (const std::exception&) {
        throw std::runtime_error("Neispravan broj za " + option + ": " + value);
    }
    if (parsed != value.size() || result > std::numeric_limits<std::size_t>::max()) {
        throw std::runtime_error("Neispravan broj za " + option + ": " + value);
    }
    return static_cast<std::size_t>(result);
}

}  // namespace

Options parse_options(int argc, char** argv) {
    Options options;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--help") {
            print_usage(std::cout);
            std::exit(0);
        }
        if (i + 1 >= argc) {
            throw std::runtime_error("Nedostaje vrijednost za opciju " + arg);
        }
        const std::string value = argv[++i];
        if (arg == "--reference") options.reference_path = value;
        else if (arg == "--reads") options.reads_path = value;
        else if (arg == "--mode") options.mode = value;
        else if (arg == "--threads") options.threads = parse_size(value, arg);
        else if (arg == "--tile-rows") options.tile_rows = parse_size(value, arg);
        else if (arg == "--tile-columns") options.tile_columns = parse_size(value, arg);
        else if (arg == "--match") options.scoring.match = parse_int(value, arg);
        else if (arg == "--mismatch") options.scoring.mismatch = parse_int(value, arg);
        else if (arg == "--gap") options.scoring.gap = parse_int(value, arg);
        else throw std::runtime_error("Nepoznata opcija: " + arg);
    }

    if (options.reference_path.empty() || options.reads_path.empty()) {
        throw std::runtime_error("Opcije --reference i --reads su obavezne");
    }
    if (options.mode != "auto" && options.mode != "full" &&
        options.mode != "rolling" &&
        options.mode != "trace" && options.mode != "wavefront" &&
        options.mode != "simd" && options.mode != "simd-omp" &&
        options.mode != "simd-wavefront" &&
        options.mode != "batch") {
        throw std::runtime_error(
            "--mode mora biti auto, full, rolling, trace, wavefront, simd, simd-omp, simd-wavefront ili batch");
    }
    if (options.mode == "wavefront" &&
        (options.tile_columns != 0 && options.tile_columns % 4 != 0)) {
        throw std::runtime_error(
            "Wavefront tile columns moraju biti pozitivan višekratnik broja 4");
    }
    if (options.scoring.match <= 0 || options.scoring.mismatch > 0 ||
        options.scoring.gap >= 0) {
        throw std::runtime_error("Očekuje se match > 0, mismatch <= 0 i gap < 0");
    }
    return options;
}

}  // namespace sw
