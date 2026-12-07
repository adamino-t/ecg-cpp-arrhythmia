// wfdb.cpp - implementation of the WFDB reader declared in wfdb.hpp

#include "wfdb.hpp"
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <map>

namespace fs = std::filesystem;
namespace wfdb {

    std::string trim(const std::string &s){
        const char* ws  = " \t\r\n";
        size_t a = s.find_first_not_of(ws);
        if(a == std::string::npos) return "";   
        size_t b = s.find_last_not_of(ws);
        return s.substr(a, b-a+1);
    }

    std::vector<unsigned char> read_bytes(const std::string& path) {

        std::ifstream in(path, std::ios::binary);
        if(!in) throw std::runtime_error("Cannot open " + path);
        return std::vector<unsigned char>(std::istreambuf_iterator<char>(in),
            std::istreambuf_iterator<char>());
    }

    // Sign-extend an n-bit two's complement value.
    int sign_extend(int value, int bits) {
        int sign_bit = 1 << (bits - 1);
        return (value & sign_bit) ? value - (1 << bits) : value;
    }

    // Format 212: every 3 bytes hold two 12-bit samples.
    //   byte0 = low 8 bits of sample A
    //   byte1 = high 4 bits of A (low nibble) | high 4 bits of B (high nibble)
    //   byte2 = low 8 bits of sample B
    // The samples alternate between the signals stored in the file.

    std::vector<int> decode_212(const std::vector<unsigned char>& b){
        std::vector<int>out;
        out.reserve(b.size() * 2 / 3 + 1);
        size_t i = 0;
        for(; i + 2 < b.size(); i += 3) {
            int a = b[i] | ((b[i + 1] & 0x0F) << 8);
            int c = b[i + 2] | ((b[i + 1] & 0xF0) << 4);
            out.push_back(sign_extend(a, 12));
            out.push_back(sign_extend(c, 12));

        }
        if(i + 1 < b.size()) { // a finale lone sample in 2 bytes
            int a = b[i] | ((b[i + 1] & 0x0F) << 8);
            out.push_back(sign_extend(a, 12));
        }
        return out;
    }

    // Format. 16: each sample is a little-endian signed 16-bit integer.
    std::vector<int> decode_16(const std::vector<unsigned char>& b) {
        std::vector<int> out;
        out.reserve(b.size() / 2);
        for(size_t i = 0; i + 1 < b.size(); i+=2) {
            out.push_back(static_cast<int16_t>(b[i] | (b[i + 1] << 8)));
        }
        return out;
    }

    int invalid_marker(int format) { return format == 212 ? - 2048 : -32768;}

    Header read_header(const std::string& hea_path) {
        std::ifstream in(hea_path);
        if(!in) throw std::runtime_error("cannot open " + hea_path);

        Header h;
        bool have_record_line = false;
        std::string line;

        while(std::getline(in, line)) {
            std::string t = trim(line);
            if(t.empty()) continue;
            if(t[0] == '#') {
                h.comments.push_back(trim(t.substr(1)));
                continue;
            }
            std::istringstream ss(t);

            if(!have_record_line) {
                // <name> <num_signals> [fs] [num_samples] [base_time] [base_date]
                std::string name, fs_tok;
                ss >> name >> h.num_signals;
                h.record_name = name.substr(0, name.find('/'));
                if(ss >> fs_tok) h.sampling_frequency = std::stod(fs_tok); /*
                "360" or "360/.."*/
                ss >> h.num_samples;
                have_record_line = true;
                continue;
        

            }

            if(static_cast<int>(h.signals.size()) >= h.num_signals) continue;
            // <file> <format> <gain(baseline)/units> <adc_res> <adc_zero> <init_val> <checksum> <block> <desc>
            SignalInfo s;
            std::string fmt_tok, gain_tok;
            ss >> s.name >> fmt_tok >> gain_tok;
            s.format = std::stoi(fmt_tok); // stops at "x" or ":" modifiers if present

            bool has_baseline = false;
            if(!gain_tok.empty()) {
                s.gain = std::stod(gain_tok);
                size_t p =gain_tok.find('(');
                if(p != std::string::npos) {
                    s.baseline = std::stoi(gain_tok.substr(p + 1));
                    has_baseline = true;
                }
                size_t u =gain_tok.find('/');
                if(u != std::string::npos) s.units = gain_tok.substr(u + 1);
            }

            if(s.gain == 0.0) s.gain = 200.0; //WFDB default

            ss >> s.adcResolution >> s.adcZero;
            if(ss >> s.initialValue) s.has_initial_value = true;
            if(ss >> s.checkSum) s.has_checksum = true;
            int block_size = 0;
            ss >> block_size;
            std::string rest;
            std::getline(ss, rest);
            s.description = trim(rest);

            if(!has_baseline) s.baseline = s.adcZero;
            h.signals.push_back(s);
            

        }

        if(!have_record_line) throw std::runtime_error("emplty header: "
            + hea_path);    
        if(static_cast<int>(h.signals.size()) != h.num_signals)
            throw std::runtime_error("header lists fewer signal lines than declared: "
                + hea_path);
        return h;
        
    }

    // ---------------------------------------------------------------- signals

    bool Record::is_valid(int signal, long i) const {
        return adc[signal][i] != invalid_marker(header.signals[signal].format);
    }

    double Record::physical(int signal, long i) const {
        const SignalInfo& s = header.signals[signal];
        return (adc[signal][i] - s.baseline) / s.gain;
    }
    
    Record read_record(const std::string& dir, const std::string& name) {
        Record r;
        r.header = read_header((fs::path(dir) / (name + ".hea")).string());
        const Header& h = r.header;
        r.adc.assign(h.num_signals, {});

        // Group signals by the file they live in (MIT-BIH: both leads share one .dat).
        std::map<std::string, std::vector<int>> by_file;
        for(int i = 0; i < h.num_signals; ++i) 
        by_file[h.signals[i].name].push_back(i);

        for(const auto& [file, sig_ids] : by_file) {
            int format = h.signals[sig_ids[0]].format;
            for(int id: sig_ids) 
                if(h.signals[id].format != format)
                throw std::runtime_error("mixed formats in one file are not supported: " + file);
            std::vector<unsigned char> bytes = read_bytes((fs::path(dir) / file).string());
            std::vector<int> flat;
            if(format == 212) flat = decode_212(bytes);
            else if(format == 16) flat = decode_16(bytes);
            else throw std::runtime_error("unsupported format " +
                std::to_string(format) + " in " + file);
            // De-interleave: frame j holds one sample of each signal in this file. 
            size_t k = sig_ids.size();
            long frames = static_cast<long>(flat.size() / k);
            if(h.num_samples > 0) {
                if(frames < h.num_samples)
                r.warnings.push_back(file + ": expected " + std::to_string(h.num_samples) 
            + " samples, found " + std::to_string(frames));
                else frames = h.num_samples; // ignore padding at the end of the file

            }

            for(size_t pos = 0; pos < k; ++pos) {
                std::vector<int>& dst = r.adc[sig_ids[pos]];
                dst.resize(frames);
                for(long j = 0; j < frames; ++j) dst[j] = flat[j * k + pos];
            }
        
        }
        // Sanity checks against the header: first sample and 16-bit checksum.
        for(int i = 0; i < h.num_signals; ++i) {
            const SignalInfo& s = h.signals[i];
            const std::vector<int>& v = r.adc[i];
            if(s.has_initial_value && !v.empty() && v[0] != s.initialValue)
                r.warnings.push_back("Signal " + std::to_string(i) + 
            ": first sample " + std::to_string(v[0]) + " != header " +
            std::to_string(s.initialValue));

            if(s.has_checksum) {
                long long sum = 0;
                for(int x: v) sum += x; 
                int16_t cs = static_cast<int16_t>(sum & 0xFFFF);
                if(cs != static_cast<int16_t>(s.checkSum))
                    r.warnings.push_back("signal " +std::to_string(i) + ": checksum "
                    + std::to_string(cs) + " != header " + std::to_string(s.checkSum));

            }
        }

        return r;

    }
    // ---------------------------------------------------------------- annotations

    // MIT annotation format: a stream of 16-bit little-endian words.
    //   top 6 bits  (A) = annotation code
    //   low 10 bits (I) = samples since the previous annotation
    // Special codes:
    //   A=59 SKIP : the next 4 bytes hold a 32-bit interval (used when I can't fit it)
    //   A=60 NUM  : I is the 'num' field for the preceding annotation
    //   A=61 SUB  : I is the 'subtype' field for the preceding annotation
    //   A=62 CHN  : I is the 'chan' field for the preceding annotation
    //   A=63 AUX  : I is a byte count; that many bytes of text follow (padded to even)
    //   A=0, I=0  : end of file
    // NUM and CHN are only written when they change, so they carry over to later annotations.

    std::vector<Annotation> read_annotations(const std::string& path) {
        std::vector<unsigned char> b = read_bytes(path);
        std::vector<Annotation> anns;

        auto word= [&](size_t p) { return static_cast<unsigned>(b[p] | (b[p + 1] << 8)); };

        size_t pos = 0;
        long time = 0;
        int cur_num = 0, cur_chan = 0;
        
        while(pos + 1 < b.size()) {
            unsigned w = word(pos);
            pos += 2;
            int A = static_cast<int>(w >> 10);
            int I = static_cast<int>(w & 0x3FF);

            if( A == 0 && I == 0) break; // end of file

            switch(A) {
                case 59: { // skip
                    if(pos + 3 >= b.size()) return anns;
                    // 32-bit value stored as high 16-bit word first, each word little-endian.
                    uint32_t hi = word(pos), lo = word(pos + 2);
                    pos +=4;
                    time += static_cast<int32_t>((hi << 16) | lo);
                    break;
                }
                case 60: //NUM
                    cur_num = sign_extend(I, 10);
                    if(!anns.empty()) anns.back().num = cur_num;
                    break;
                case 61: //SUB
                    if(!anns.empty()) anns.back().subtype = sign_extend(I, 10);
                    break;
                case 62: //CHNf
                    cur_chan = I;
                    if( !anns.empty()) anns.back().channel = cur_chan;
                    break;
                case 63 : { //AUX
                    size_t len = static_cast<size_t>(I);
                    if(pos + len > b.size()) len = b.size() - pos;
                    std::string aux(b.begin() + pos, b.begin() + pos + len);
                    pos+= len + (len & 1);
                    while(!aux.empty() && aux.back() == '\0') aux.pop_back();
                    if(!anns.empty()) anns.back().aux = aux;
                    break;

                }
                default : { //an ordinary annotation
                    time += I;
                    Annotation a;
                    a.sample = time;
                    a.code = A;
                    a.symbol = code_to_symbol(A);
                    a.num = cur_num;
                    a.channel = cur_chan;
                    anns.push_back(a);
                    break;

                }
                
            }
        }
        return anns;
    }

    //Annotation codes from WFDB's ecgcodes.h
    std::string code_to_symbol(int code) {
        static const char* table[] = {
            " ",  // 0  NOTQRS
            "N",  // 1  normal beat
            "L",  // 2  left bundle branch block beat
            "R",  // 3  right bundle branch block beat
            "a",  // 4  aberrated atrial premature beat
            "V",  // 5  premature ventricular contraction
            "F",  // 6  fusion of ventricular and normal beat
            "J",  // 7  nodal (junctional) premature beat
            "A",  // 8  atrial premature beat
            "S",  // 9  supraventricular premature beat
            "E",  // 10 ventricular escape beat
            "j",  // 11 nodal (junctional) escape beat
            "/",  // 12 paced beat
            "Q",  // 13 unclassifiable beat
            "~",  // 14 signal quality change
            "",   // 15 (unused)
            "|",  // 16 isolated QRS-like artifact
            "",   // 17 (unused)
            "s",  // 18 ST change
            "T",  // 19 T-wave change
            "*",  // 20 systole
            "D",  // 21 diastole
            "\"", // 22 comment annotation
            "=",  // 23 measurement annotation
            "p",  // 24 P-wave peak
            "B",  // 25 bundle branch block beat (unspecified)
            "^",  // 26 non-conducted pacer spike
            "t",  // 27 T-wave peak
            "+",  // 28 rhythm change
            "u",  // 29 U-wave peak
            "?",  // 30 learning
            "!",  // 31 ventricular flutter wave
            "[",  // 32 start of ventricular flutter/fibrillation
            "]",  // 33 end of ventricular flutter/fibrillation
            "e",  // 34 atrial escape beat
            "n",  // 35 supraventricular escape beat
            "@",  // 36 link to external data
            "x",  // 37 non-conducted P-wave (blocked APC)
            "f",  // 38 fusion of paced and normal beat
            "(",  // 39 waveform onset
            ")",  // 40 waveform end
            "r",  // 41 R-on-T premature ventricular contraction
        };   

        const int n = static_cast<int>(sizeof(table) / sizeof(table[0]));
        if(code >= 0 && code < n && table[code][0] != '\0') return table[code];
        return "[" + std::to_string(code) + "]";
    }

    bool is_beat(const std::string& symbol){
        static const std::string beats = "NLRBAaJSVrFejnE/fQ";
        return symbol.size() == 1 && beats.find(symbol[0]) != std::string::npos;

    }



    
    


} // namespace wfdb