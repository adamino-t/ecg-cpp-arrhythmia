#pragma once
#include <cstddef>
#include <vector>
#include "ecg/types.hpp"
#include "ecg/ecg_model.hpp"

namespace ecg {
/*the orchestrator. It owns one ECGModel and runs its steps in order. It has no algorithm code of its own.*/
class ECGAnalyzer {
    private:
        ECGModel model_;    //Filters, R-peak detector, segmenter, features and classifier
    public:
        explicit ECGAnalyzer(double fs);                              //Builds the default pipeline
        std::vector<double> preprocess(const ECGRecord& rec);         //Runs the filter chain
        std::vector<std::size_t> detectPeaks(const ECGRecord& rec);   //Filter, then detect. Useful for week 2 on its own
        void startStream();                                           //Streaming mode: reset before the first sample
        bool pushSample(double x, std::size_t& rPeak);                //One raw sample in. True when a beat was just confirmed
        std::size_t streamStateBytes() const;                         //Memory held by the stream state
        void train(const std::vector<ECGRecord>& trainRecords);       //Segments the beats, fits PCA, then fits the model
        std::vector<BeatResult> analyze(const ECGRecord& rec);        //Runs the full pipeline on one test record
};

} // namespace ecg
