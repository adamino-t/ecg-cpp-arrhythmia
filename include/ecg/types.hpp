#pragma once
#include <cstddef>
#include <string>
#include <vector>

namespace ecg {

    enum class BeatClass { N, S, V, F, Q };

    struct Annotation {
        std::size_t sample;
        char symbol;
    };

    struct ECGRecord {
        std::string id;
        double fs = 360.0;
        std::vector<double> signal;
        std::vector<Annotation> annotations;
    };

    struct Beat {
        std::string recordId;
        std::size_t rPeak, start, end;
        double rrPrev, rrNext; 
        BeatClass trueLabel;
    };

    struct BeatResult {
        std::string recordId;
        std::size_t rPeak;
        BeatClass predicted, actual; 
    };
} //namespace ecg