#pragma once
#include <vector>
#include <Eigen/Dense>

namespace ecg {

class LogisticRegression {
    private:
        Eigen::VectorXd weights_;
        double bias_ = 0.0;
        double learningRate_;               //Training settings
        int epochs_;
        Eigen::VectorXd featMean_, featStd_; //Per-feature normalization, learned in fit()
        bool trained_ = false;              //predict() refuses to run until this is true
        static double sigmoid(double z);
    public:
        LogisticRegression(double learningRate, int epochs);                //Constructor
        void fit(const Eigen::MatrixXd& X, const std::vector<int>& y);     //Trains the model
        double predictProba(const Eigen::VectorXd& x) const;               //Probability that a beat is abnormal
        int predict(const Eigen::VectorXd& x, double threshold = 0.5) const; //Class label
        bool isTrained() const;
};

} // namespace ecg
