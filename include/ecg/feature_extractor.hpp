#pragma once
#include <vector>
#include <Eigen/Dense>
#include "ecg/types.hpp"

namespace ecg {

class FeatureExtractor {
    private:
        bool usePCA_;                   //Whether to project the waveform
        int nComponents_;               //Number of PCA components to keep
        bool pcaFitted_ = false;        //Guards against calling extract() before fit()
        Eigen::VectorXd mean_;          //Training mean of the waveforms
        Eigen::MatrixXd components_;    //The top eigenvectors
    public:
        FeatureExtractor(bool usePCA, int nComponents);  //Constructor
        void fit(const std::vector<Beat>& beats, const std::vector<ECGRecord>& records);  //Learns the PCA from training beats
        Eigen::VectorXd extract(const Beat& beat, const ECGRecord& rec) const;            //Feature vector for one beat
        Eigen::MatrixXd extractAll(const std::vector<Beat>& beats, const std::vector<ECGRecord>& records) const; //One row per beat
        int dimension() const;  //Feature vector length
};

} // namespace ecg
