// record_loader.cpp - reads the CSVs written by wfdb_to_csv
#include "ecg/record_loader.hpp"
#include <fstream>
#include <stdexcept>
#include <string>

namespace ecg {

namespace {
    //Splits one CSV line into fields, handling "quoted" fields and "" escapes
    std::vector<std::string> splitCsv(const std::string& line) {
        std::vector<std::string> fields(1);
        bool quoted = false;
        for (std::size_t i = 0; i < line.size(); ++i) {
            char c = line[i];
            if (quoted) {
                if (c == '"' && i + 1 < line.size() && line[i + 1] == '"') { fields.back() += '"'; ++i; }
                else if (c == '"') quoted = false;
                else fields.back() += c;
            } else if (c == '"') quoted = true;
            else if (c == ',') fields.emplace_back();
            else if (c != '\r') fields.back() += c;
        }
        return fields;
    }
}

RecordLoader::RecordLoader(std::filesystem::path dataDir) : dataDir_(std::move(dataDir)) {}

ECGRecord RecordLoader::load(const std::string& id) const {
    ECGRecord rec;
    rec.id = id;
    rec.signal = readSignal(dataDir_ / (id + "_signal.csv"));
    rec.annotations = readAnnotations(dataDir_ / (id + "_annotations.csv"));

    for (const Annotation& a : rec.annotations)
        if (a.sample >= rec.signal.size())
            throw std::runtime_error("record " + id + ": annotation at sample " + std::to_string(a.sample)
                                     + " is past the end of the signal (" + std::to_string(rec.signal.size()) + ")");
    return rec;
}

//Columns: sample, time_s, lead1_mV, lead2_mV. Only the first lead (MLII in most records) is kept.
std::vector<double> RecordLoader::readSignal(const std::filesystem::path& file) const {
    std::ifstream in(file);
    if (!in) throw std::runtime_error("cannot open " + file.string());
    std::vector<double> signal;
    std::string line;
    std::getline(in, line);   //Header
    while (std::getline(in, line)) {
        std::vector<std::string> f = splitCsv(line);
        if (f.size() < 3) continue;
        //An empty cell marks an invalid sample: repeat the previous value
        if (f[2].empty()) signal.push_back(signal.empty() ? 0.0 : signal.back());
        else signal.push_back(std::stod(f[2]));
    }
    if (signal.empty()) throw std::runtime_error("no samples in " + file.string());
    return signal;
}

//Columns: sample, time_s, symbol, is_beat, subtype, channel, num, aux_note
std::vector<Annotation> RecordLoader::readAnnotations(const std::filesystem::path& file) const {
    std::ifstream in(file);
    if (!in) throw std::runtime_error("cannot open " + file.string());
    std::vector<Annotation> anns;
    std::string line;
    std::getline(in, line);   //Header
    while (std::getline(in, line)) {
        std::vector<std::string> f = splitCsv(line);
        if (f.size() < 3 || f[2].empty()) continue;
        anns.push_back({static_cast<std::size_t>(std::stoul(f[0])), f[2][0]});
    }
    return anns;
}

void RecordLoader::writeCsv(const std::filesystem::path& out, const std::vector<double>& values) {
    std::ofstream os(out);
    if (!os) throw std::runtime_error("cannot write " + out.string());
    os << "value\n";
    for (double v : values) os << v << '\n';
}

} // namespace ecg
