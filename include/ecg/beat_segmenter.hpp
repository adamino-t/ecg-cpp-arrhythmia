#pragma once
#include <cstddef>
#include <vector>
#include "ecg/types.hpp"

namespace ecg {

class BeatSegmenter {
    private:
        double fs_;                     //Sampling rate
        std::size_t before_, after_;    //Window size in samples (e.g. 90 before / 144 after, ~250/400 ms)
        std::size_t matchTolerance_;    //How far a peak can be from an annotation and still take its label
    public:
        BeatSegmenter(double fs, std::size_t before, std::size_t after);   //Constructor
        std::vector<Beat> segment(const ECGRecord& rec, const std::vector<std::size_t>& peaks) const; //Builds the beats
};

} // namespace ecg
