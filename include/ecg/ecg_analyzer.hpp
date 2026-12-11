#pragma once
#include <cstddef>
#include <vector>
#include "ecg/types.hpp"
#include "ecg/biquad_filter.hpp"
#include "ecg/rpeak_detector.hpp"
#include "ecg/beat_segmenter.hpp"
#include "ecg/feature_extractor.hpp"
#include "ecg/logistic_regression.hpp"

namespace ecg {

class ECGAnalyzer {
    private:
        double fs_;                         //Sampling rate
        std::vector<BiquadFilter> filters_; //The bandpass and notch chain
        RPeakDetector detector_;
        BeatSegmenter segmenter_;
        FeatureExtractor features_;
        LogisticRegression model_;
    public:
        explicit ECGAnalyzer(double fs);                              //Builds the default pipeline
        std::vector<double> preprocess(const ECGRecord& rec);         //Runs the filter chain
        std::vector<std::size_t> detectPeaks(const ECGRecord& rec);   //Filter, then detect. Useful for week 2 on its own
        void train(const std::vector<ECGRecord>& trainRecords);       //Segments the beats, fits PCA, then fits the model
        std::vector<BeatResult> analyze(const ECGRecord& rec);        //Runs the full pipeline on one test record
};

} // namespace ecg
