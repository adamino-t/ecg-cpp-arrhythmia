#pragma once
#include <cstddef>
#include <vector>

namespace ecg {

class RPeakDetector {
    private:
        double fs_;                             //Sampling rate
        std::size_t integrationWindow_;         //About 150 ms in samples (54 at 360 Hz)
        std::size_t refractory_;                //About 200 ms. Peaks this close to the last one are ignored
        double signalLevel_ = 0.0, noiseLevel_ = 0.0; //Running estimates that get updated at each peak
        double threshold_ = 0.0;                //Current decision threshold, computed from the two levels
        std::size_t lastPeak_ = 0;              //Index of the most recent accepted peak

        //The Pan-Tompkins stages
        std::vector<double> derivative(const std::vector<double>& x) const;
        static std::vector<double> square(const std::vector<double>& x);
        std::vector<double> movingIntegrate(const std::vector<double>& x) const;
    public:
        explicit RPeakDetector(double fs);                                     //Constructor
        std::vector<std::size_t> detect(const std::vector<double>& filtered);  //Returns the R-peak indices
        void reset();                                                          //Reinitializes the thresholds for a new record
};

} // namespace ecg
