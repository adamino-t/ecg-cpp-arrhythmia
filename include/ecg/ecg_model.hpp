#pragma once
#include <cstddef>
#include <vector>
#include <Eigen/Dense>
#include "ecg/types.hpp"

namespace ecg {

/*Everything the pipeline computes, in one class. It does the five jobs that used to be five separate classes,
in the order a signal goes through them:
    1) Filtering      - a chain of biquad (second-order IIR) sections: 5 Hz highpass, 15 Hz lowpass, 60 Hz notch
    2) R-peak finding - Pan-Tompkins: derivative, square, moving-window integration, adaptive thresholds
    3) Segmentation   - cuts a window around each R-peak and labels it from the nearest annotation
    4) Features       - RR intervals plus the beat waveform (projected with PCA)
    5) Classifier     - one-vs-rest logistic regression over the five AAMI classes, trained with gradient descent
ECGAnalyzer owns one ECGModel and calls these steps in order.*/
class ECGModel {
    private:
        // ---------------------------------------------------------------- 1) Filtering
        //One biquad section: its coefficients and its last two inputs and outputs
        struct Biquad {
            double b0, b1, b2;          //Numerator (feedforward) coefficients
            double a1, a2;              //Denominator (feedback) coefficients, a0 normalized to 1
            double x1 = 0.0, x2 = 0.0;  //Previous two inputs
            double y1 = 0.0, y2 = 0.0;  //Previous two outputs
        };
        std::vector<Biquad> filters_;   //The bandpass and notch chain, applied in order

        static Biquad lowpass(double fc, double fs);           //Designs a lowpass section
        static Biquad highpass(double fc, double fs);          //Designs a highpass section
        static Biquad notch(double f0, double fs, double Q);   //Designs a notch section
        static double processSample(Biquad& f, double x);      //One sample in, one sample out

        // ---------------------------------------------------------------- 2) R-peak detection
        double fs_;                                     //Sampling rate
        std::size_t integrationWindow_;                 //About 150 ms in samples (54 at 360 Hz)
        std::size_t refractory_;                        //About 200 ms. Peaks this close to the last one are ignored
        double signalLevel_ = 0.0, noiseLevel_ = 0.0;   //Running estimates that get updated at each peak
        double threshold_ = 0.0;                        //Current decision threshold, computed from the two levels
        std::size_t lastPeak_ = 0;                      //Index (in the integrated signal) of the most recent accepted peak
        double rrAverage_ = 0.0;                        //Running RR average in samples, used for search-back

        std::vector<double> derivative(const std::vector<double>& x) const;
        static std::vector<double> square(const std::vector<double>& x);
        std::vector<double> movingIntegrate(const std::vector<double>& x) const;
        void resetDetector();                           //Reinitializes the thresholds for a new record

        // ---------------------------------------------------------------- 3) Segmentation
        std::size_t before_, after_;    //Window size in samples (90 before / 144 after, ~250/400 ms)
        std::size_t matchTolerance_;    //How far a peak can be from an annotation and still take its label

        static bool isBeatSymbol(char symbol);          //True for the MIT-BIH symbols that mark a heartbeat
        static BeatClass symbolToClass(char symbol);    //MIT-BIH symbol -> AAMI class

        // ---------------------------------------------------------------- 4) Features
        bool usePCA_;                   //Project the waveform with PCA (true) or just downsample it (false)
        int nComponents_;               //Number of PCA components to keep
        int downsample_ = 4;            //Keep every 4th waveform sample when PCA is off
        bool pcaFitted_ = false;        //Guards against extracting features before fitFeatures()
        Eigen::VectorXd pcaMean_;       //Training mean of the waveforms
        Eigen::MatrixXd components_;    //The top eigenvectors, one per column

        Eigen::VectorXd waveform(const Beat& beat, const ECGRecord& rec) const; //The beat's samples, mean removed

        // ---------------------------------------------------------------- 5) Classifier
        static constexpr int kNumClasses = 5;   //N, S, V, F, Q
        Eigen::MatrixXd weights_;               //One row of weights per class
        Eigen::VectorXd bias_;                  //One bias per class
        double learningRate_;                   //Training settings
        int epochs_;
        Eigen::VectorXd featMean_, featStd_;    //Per-feature normalization, learned in fitClassifier()
        bool trained_ = false;                  //predict() refuses to run until this is true

        static double sigmoid(double z);

    public:
        explicit ECGModel(double fs, bool usePCA = true, int nComponents = 12,
                          double learningRate = 0.5, int epochs = 500);

        // 1) Filtering
        std::vector<double> filter(const std::vector<double>& x);    //Runs the whole chain over one record

        // 2) R-peak detection
        std::vector<std::size_t> detectPeaks(const std::vector<double>& filtered); //Returns the R-peak indices

        // 3) Segmentation
        std::vector<Beat> segment(const ECGRecord& rec, const std::vector<std::size_t>& peaks) const; //Builds the beats

        // 4) Features
        void fitFeatures(const std::vector<Beat>& beats, const std::vector<ECGRecord>& records); //Learns the PCA from training beats
        Eigen::VectorXd extractFeatures(const Beat& beat, const ECGRecord& rec, double averageRR) const; //Feature vector for one beat
        Eigen::MatrixXd extractAllFeatures(const std::vector<Beat>& beats, const std::vector<ECGRecord>& records) const; //One row per beat
        int featureDimension() const;  //Feature vector length

        // 5) Classifier
        void fitClassifier(const Eigen::MatrixXd& X, const std::vector<BeatClass>& y); //Trains the model
        Eigen::VectorXd predictProba(const Eigen::VectorXd& x) const;   //One probability per class (one-vs-rest)
        BeatClass predict(const Eigen::VectorXd& x) const;              //The class with the highest probability
        bool isTrained() const;
};

} // namespace ecg
