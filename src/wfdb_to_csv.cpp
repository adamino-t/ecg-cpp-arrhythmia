// wfdb_to_csv.cpp - convert MIT-BIH records to CSV
//
// Usage:
//   wfdb_to_csv <input_dir> <output_dir> [record ...]
//
// With no record names, every record listed in <input_dir>/RECORDS is converted.
// For each record it writes:
//   <output_dir>/<record>_signal.csv       sample, time_s, one column per lead (mV)
//   <output_dir>/<record>_annotations.csv  sample, time_s, symbol, is_beat, ...

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include "wfdb.hpp"

namespace fs = std::filesystem;

namespace {

    // Quote a CSV field if it contains a comma, quote or newline.
    std::string csvField(const std::string& s) {
        if(s.find_first_of(",\"\n\r") == std::string::npos) return s;
        std::string out = "\"";
        for(char c: s) {
            if(c == '"'){
                out += '"';
            } 
            out += c;
        }

        return out + "\"";
    }

    void writeSignalCSV(const wfdb::Record& r, const fs::path& path) {
        const wfdb::Header& h = r.header;
        std::string buf;
        buf.reserve(static_cast<size_t>(r.length()) * 32 + 256);

        buf+= "sample, time_s";
        for(int s = 0; s < h.num_signals; ++s) {
            std::string name = h.signals[s].description.empty() ? "sig" + std::to_string(s) : 
            h.signals[s].description;
            buf += ", " + csvField(name + "_" + h.signals[s].units);
        }
        buf += "\n";

        char cell[64];
        for(long i = 0; i < r.length(); ++i){
            std::snprintf(cell, sizeof(cell), "%ld,%.6f", i, i / h.sampling_frequency);
            buf += cell;
            for(int s= 0; s < h.num_signals; ++s) {
                if(r.is_valid(s, i)) {
                    std::snprintf(cell, sizeof(cell), ",%.6g", r.physical(s, i));
                    buf += cell;
                } else {
                    buf += ',';
                }
            }

            buf += "\n";
        }

        std::ofstream out(path, std::ios::binary);
        if(!out) throw std::runtime_error("Cannot Write " + path.string());
        out.write(buf.data(), static_cast<std::streamsize>(buf.size()));
    }

    void write_annotation_csv(const std::vector<wfdb::Annotation>& anns, 
        double fs_hz, const fs::path& path) {

            std::ofstream out(path, std::ios::binary);
            if(!out) throw std::runtime_error("cannot write " + path.string());
            out << "sample, time_s, symbol, is_beat, subtype, channel, num, aux_note\n";
            char t[32];
            for(const auto& a: anns) {
                std::snprintf(t, sizeof(t), "%.6f", a.sample / fs_hz);
                out << a.sample << ',' << t << ',' << csvField(a.symbol) << ','
                    << (wfdb::is_beat(a.symbol) ? 1 : 0) << ',' << a.subtype << ',' <<
                    a.channel << ',' << a.num << ',' << csvField(a.aux) << '\n';
                
            }

    }

    std::vector<std::string> read_record_list(const fs::path& dir) {

        std::ifstream in(dir / "RECORDS");
        if(!in) throw std::runtime_error("No RECORDS file in " + dir.string());
        std::vector<std::string> names;
        std::string line;
        while(std::getline(in, line)) {
            while(!line.empty() && (line.back() == '\r' || line.back() == ' '))
                line.pop_back();
                if(!line.empty()) names.push_back(line);
        }
        return names;
    }

    
} //namespace

int main(int argc, char** argv) {
    if(argc < 3) {
        std::cerr << "usage: " << argv[0] << " <input_dir> <output_dir> [record ...]\n";
        return 2;
    }
    fs::path in_dir = argv[1];
    fs::path out_dir = argv[2];

    try {
        std::vector<std::string> records(argv + 3, argv +argc);
        if(records.empty()) records = read_record_list(in_dir);
        fs::create_directories(out_dir);

        int failures = 0; 
        for(const std::string& name: records) {
            try {
                wfdb::Record r = wfdb::read_record(in_dir.string(), name);
                auto anns = wfdb::read_annotations((in_dir / (name + ".atr")).string());
                writeSignalCSV(r, out_dir / (name + "_signal.csv"));
                write_annotation_csv(anns, r.header.sampling_frequency, 
                    out_dir / (name + "_annotations.csv"));
                    
                long beats = 0;
                for(const auto& a:anns) beats+= wfdb::is_beat(a.symbol);
                std::cout << name <<": " << r.length() << " samples x " 
                    << r.header.num_signals << " leads, " << anns.size() << " annotations ("
                    << beats << " beats)\n";
                for(const auto& w: r.warnings) std::cout << " warning: " << w
                << '\n';
            } catch(const std::exception& e) {
                std::cerr << name << ": ERROR " << e.what() << '\n';
                ++failures;
            }
        }
         return failures == 0 ? 0 : 1;
        
    } catch(const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << '\n';
        return 1;
    }
}