#include "ecg/ecg_analyzer.hpp"
#include "ecg/record_loader.hpp"
#include "ecg/detection_scorer.hpp"
#include "ecg/confusion_matrix.hpp"
#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

// --stream: runs every record through pushSample() one sample at a time and checks that the R-peaks are
// identical to detectPeaks(). Reports the time per sample, the detection delay and the stream's memory.
static int runStream(ecg::RecordLoader& loader, const std::vector<std::string>& ids, double fs) {
    ecg::ECGAnalyzer analyzer(fs);
    std::vector<double> delaysMs;           //Beats confirmed after the learning phase
    std::size_t startupBeats = 0;           //Beats inside the first 2 s, only reportable once learning ends
    const std::size_t learnLength = static_cast<std::size_t>(2.0 * fs);
    double totalSeconds = 0.0;
    std::size_t totalSamples = 0, learningBytes = 0, steadyBytes = 0, mismatches = 0;

    for (const std::string& id : ids) {
        ecg::ECGRecord rec = loader.load(id);
        std::vector<std::size_t> batch = analyzer.detectPeaks(rec);

        std::vector<std::size_t> stream;
        std::vector<std::size_t> confirmedAt;   //Sample index at which pushSample() returned true
        stream.reserve(batch.size() + 16);
        confirmedAt.reserve(batch.size() + 16);
        analyzer.startStream();
        std::size_t r;
        auto t0 = std::chrono::steady_clock::now();
        for (std::size_t n = 0; n < rec.signal.size(); ++n) {
            if (analyzer.pushSample(rec.signal[n], r)) { stream.push_back(r); confirmedAt.push_back(n); }
            if (n == 700) learningBytes = std::max(learningBytes, analyzer.streamStateBytes());
        }
        auto t1 = std::chrono::steady_clock::now();
        steadyBytes = std::max(steadyBytes, analyzer.streamStateBytes());
        totalSeconds += std::chrono::duration<double>(t1 - t0).count();
        totalSamples += rec.signal.size();

        for (std::size_t k = 0; k < stream.size(); ++k) {
            if (stream[k] < learnLength) { ++startupBeats; continue; }
            delaysMs.push_back(1000.0 * static_cast<double>(confirmedAt[k] - stream[k]) / fs);
        }

        bool same = stream == batch;
        if (!same) ++mismatches;
        std::cout << id << ": batch " << batch.size() << ", stream " << stream.size()
                  << (same ? "  identical" : "  DIFFERENT") << "\n";
        if (!same) {
            std::size_t k = 0;
            while (k < stream.size() && k < batch.size() && stream[k] == batch[k]) ++k;
            std::cout << "    first difference at beat " << k << ": batch "
                      << (k < batch.size() ? std::to_string(batch[k]) : "-") << ", stream "
                      << (k < stream.size() ? std::to_string(stream[k]) : "-") << "\n";
        }
    }

    std::sort(delaysMs.begin(), delaysMs.end());
    double mean = 0.0;
    for (double d : delaysMs) mean += d;
    mean /= static_cast<double>(delaysMs.size());
    std::size_t late = static_cast<std::size_t>(std::count_if(delaysMs.begin(), delaysMs.end(),
                                                               [](double d) { return d > 300.0; }));
    std::cout << "\nStream = batch on " << ids.size() - mismatches << " of " << ids.size() << " records\n"
              << "Time per sample: " << 1e6 * totalSeconds / static_cast<double>(totalSamples)
              << " us (budget " << 1e6 / fs << " us at " << fs << " Hz)\n"
              << "Detection delay: mean " << mean << " ms, median " << delaysMs[delaysMs.size() / 2]
              << " ms, max " << delaysMs.back() << " ms (" << delaysMs.size() << " beats; "
              << late << " confirmed over 300 ms late, mostly by search-back)\n"
              << "Stream state: " << steadyBytes << " bytes (" << learningBytes << " during the 2 s learning phase)\n"
              << "Startup latency: " << 1000.0 * static_cast<double>(learnLength) / fs
              << " ms of learning; the " << startupBeats << " beats inside it are reported when it ends\n";
    return mismatches == 0 ? 0 : 1;
}

int main(int argc, char** argv) {
    std::string dataDir = "data/csv";
    bool stream = false;
    for (int a = 1; a < argc; ++a) {
        std::string arg = argv[a];
        if (arg == "--stream") stream = true;
        else dataDir = arg;
    }

    // Standard patient-wise split (de Chazal et al., 2004). Paced records 102, 104, 107, 217 are left out.
    const std::vector<std::string> ds1 = {"101","106","108","109","112","114","115","116","118","119","122",
                                          "124","201","203","205","207","208","209","215","220","223","230"};
    const std::vector<std::string> ds2 = {"100","103","105","111","113","117","121","123","200","202","210",
                                          "212","213","214","219","221","222","228","231","232","233","234"};

    ecg::RecordLoader loader(dataDir);
    if (stream) {
        std::vector<std::string> all = ds1;
        all.insert(all.end(), ds2.begin(), ds2.end());
        return runStream(loader, all, 360.0);
    }
    ecg::ECGAnalyzer analyzer(360.0);

    std::vector<ecg::ECGRecord> train;
    for (const std::string& id : ds1) train.push_back(loader.load(id));

    auto t0 = std::chrono::steady_clock::now();
    analyzer.train(train);
    auto t1 = std::chrono::steady_clock::now();

    ecg::DetectionScorer scorer(54);   // ±150 ms at 360 Hz
    ecg::ConfusionMatrix cm;
    for (const std::string& id : ds2) {
        ecg::ECGRecord rec = loader.load(id);
        std::vector<std::size_t> peaks = analyzer.detectPeaks(rec);
        scorer.score(peaks, rec.annotations);
        cm.addAll(analyzer.analyze(rec));
        const std::string beatSymbols = "NLRBAaJSVrFejnE/fQ";
        std::vector<std::size_t> truePeaks;
        for (const ecg::Annotation& a : rec.annotations)
            if (beatSymbols.find(a.symbol) != std::string::npos)
                truePeaks.push_back(a.sample);

        auto hrv = [&](const std::vector<std::size_t>& p) {
            std::ostringstream os;
            os << std::fixed << std::setprecision(1) << ecg::ECGModel::heartRate(p, rec.fs) << " BPM, "
               << std::setprecision(0) << "SDNN " << ecg::ECGModel::sdnn(p, rec.fs) << " ms, "
               << "RMSSD " << ecg::ECGModel::rmssd(p, rec.fs) << " ms";
            return os.str();
        };
        std::cout << id << ": " << hrv(peaks) << " (annotated: " << hrv(truePeaks) << ")\n";
    }
    auto t2 = std::chrono::steady_clock::now();

    std::cout << "Detection (DS2): Se = " << scorer.sensitivity() << ", PPV = " << scorer.ppv() << "\n\n";
    cm.print(std::cout);
    std::cout << "Training: " << std::chrono::duration<double>(t1 - t0).count() << " s, "
              << "testing: " << std::chrono::duration<double>(t2 - t1).count() << " s\n";
}
