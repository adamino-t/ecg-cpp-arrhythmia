#include "ecg/ecg_analyzer.hpp"
#include "ecg/record_loader.hpp"
#include "ecg/detection_scorer.hpp"
#include "ecg/confusion_matrix.hpp"
#include <chrono>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    const std::string dataDir = argc > 1 ? argv[1] : "data/csv";

    // Standard patient-wise split (de Chazal et al., 2004). Paced records 102, 104, 107, 217 are left out.
    const std::vector<std::string> ds1 = {"101","106","108","109","112","114","115","116","118","119","122",
                                          "124","201","203","205","207","208","209","215","220","223","230"};
    const std::vector<std::string> ds2 = {"100","103","105","111","113","117","121","123","200","202","210",
                                          "212","213","214","219","221","222","228","231","232","233","234"};

    ecg::RecordLoader loader(dataDir);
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
        scorer.score(analyzer.detectPeaks(rec), rec.annotations);
        cm.addAll(analyzer.analyze(rec));
    }
    auto t2 = std::chrono::steady_clock::now();

    std::cout << "Detection (DS2): Se = " << scorer.sensitivity() << ", PPV = " << scorer.ppv() << "\n\n";
    cm.print(std::cout);
    std::cout << "Training: " << std::chrono::duration<double>(t1 - t0).count() << " s, "
              << "testing: " << std::chrono::duration<double>(t2 - t1).count() << " s\n";
}
