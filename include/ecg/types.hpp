#pragma once
#include <cstddef>
#include <string>
#include <vector>

namespace ecg {

    //the five AAMI beat categories: N (normal), S (supraventricular), V (ventricular), F (fusion), Q (unknown/paced).
    enum class BeatClass { N, S, V, F, Q }; 

    //one label from the .atr file
    struct Annotation {
        std::size_t sample;
        char symbol;
    };
    //one full 30 minute recording
    struct ECGRecord {
        std::string id;
        double fs = 360.0;
        std::vector<double> signal;
        std::vector<Annotation> annotations;
    };
    //one segmented heartbeat
    struct Beat {
        std::string recordId;
        std::size_t rPeak, start, end;
        double rrPrev, rrNext; 
        BeatClass trueLabel;
    };
    
    struct BeatResult {//the output for one classified beat
        std::string recordId;
        std::size_t rPeak;
        BeatClass predicted, actual; 
    };
} //namespace ecg