// detection_scorer.cpp - compares detected R-peaks with the annotated beats
#include "ecg/detection_scorer.hpp"
#include <string>

namespace ecg {

namespace {
    //Only these annotation symbols are heartbeats (others mark rhythm changes, noise, comments...)
    bool isBeatSymbol(char s) {
        static const std::string beats = "NLRBAaJSVrFejnE/fQ";
        return beats.find(s) != std::string::npos;
    }
}

DetectionScorer::DetectionScorer(std::size_t toleranceSamples) : tolerance_(toleranceSamples) {}

//Both lists are sorted by sample, so walk through them together:
//a detection within the tolerance of a beat is a match (TP), a detection with no beat is FP, a beat with no detection is FN.
void DetectionScorer::score(const std::vector<std::size_t>& detected, const std::vector<Annotation>& truth) {
    std::vector<std::size_t> beats;
    for (const Annotation& a : truth)
        if (isBeatSymbol(a.symbol)) beats.push_back(a.sample);

    std::size_t i = 0, j = 0;
    while (i < detected.size() && j < beats.size()) {
        std::size_t d = detected[i], t = beats[j];
        std::size_t distance = d > t ? d - t : t - d;
        if (distance <= tolerance_) { ++tp_; ++i; ++j; }
        else if (d < t)             { ++fp_; ++i; }
        else                        { ++fn_; ++j; }
    }
    fp_ += detected.size() - i;
    fn_ += beats.size() - j;
}

double DetectionScorer::sensitivity() const {
    return tp_ + fn_ == 0 ? 0.0 : static_cast<double>(tp_) / static_cast<double>(tp_ + fn_);
}

double DetectionScorer::ppv() const {
    return tp_ + fp_ == 0 ? 0.0 : static_cast<double>(tp_) / static_cast<double>(tp_ + fp_);
}

} // namespace ecg
