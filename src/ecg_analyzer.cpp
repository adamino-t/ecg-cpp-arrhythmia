// ecg_analyzer.cpp - runs the ECGModel steps in order
#include "ecg/ecg_analyzer.hpp"

namespace ecg {

ECGAnalyzer::ECGAnalyzer(double fs) : model_(fs) {}

std::vector<double> ECGAnalyzer::preprocess(const ECGRecord& rec) {
    return model_.filter(rec.signal);
}

std::vector<std::size_t> ECGAnalyzer::detectPeaks(const ECGRecord& rec) {
    return model_.detectPeaks(preprocess(rec));
}

void ECGAnalyzer::startStream() { model_.startStream(); }

bool ECGAnalyzer::pushSample(double x, std::size_t& rPeak) { return model_.pushSample(x, rPeak); }

std::size_t ECGAnalyzer::streamStateBytes() const { return model_.streamStateBytes(); }

void ECGAnalyzer::train(const std::vector<ECGRecord>& trainRecords) {
    //1) Detect and segment the beats of every training record
    std::vector<Beat> beats;
    for (const ECGRecord& rec : trainRecords) {
        std::vector<Beat> recBeats = model_.segment(rec, detectPeaks(rec));
        beats.insert(beats.end(), recBeats.begin(), recBeats.end());
    }
    //2) Learn the PCA from the training beats only, then turn every beat into a feature vector
    model_.fitFeatures(beats, trainRecords);
    Eigen::MatrixXd X = model_.extractAllFeatures(beats, trainRecords);
    //3) Fit the classifier on the features and the true labels
    std::vector<BeatClass> y;
    y.reserve(beats.size());
    for (const Beat& b : beats) y.push_back(b.trueLabel);
    model_.fitClassifier(X, y);
}

std::vector<BeatResult> ECGAnalyzer::analyze(const ECGRecord& rec) {
    std::vector<Beat> beats = model_.segment(rec, detectPeaks(rec));
    Eigen::MatrixXd X = model_.extractAllFeatures(beats, {rec});
    std::vector<BeatResult> results;
    results.reserve(beats.size());
    for (std::size_t i = 0; i < beats.size(); ++i) {
        BeatClass predicted = model_.predict(X.row(static_cast<Eigen::Index>(i)).transpose());
        results.push_back({rec.id, beats[i].rPeak, predicted, beats[i].trueLabel});
    }
    return results;
}

} // namespace ecg
