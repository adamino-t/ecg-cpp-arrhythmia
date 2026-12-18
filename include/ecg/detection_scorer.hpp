#pragma once
#include <cstddef>
#include <vector>
#include "ecg/types.hpp"

namespace ecg {

/*compares the detected peaks against the annotated beats. 
A detection counts as a match if it falls within ±150 ms of an annotation. 
It reports sensitivity and PPV, your first real result.*/
class DetectionScorer {
    private:
        std::size_t tolerance_;                 //Match window in samples (54 at 360 Hz)
        std::size_t tp_ = 0, fp_ = 0, fn_ = 0;  //Running totals across records
    public:
        explicit DetectionScorer(std::size_t toleranceSamples); //Constructor
        void score(const std::vector<std::size_t>& detected, const std::vector<Annotation>& truth); //Adds one record's counts
        double sensitivity() const; //TP / (TP + FN)
        double ppv() const;         //TP / (TP + FP)
};

} // namespace ecg
