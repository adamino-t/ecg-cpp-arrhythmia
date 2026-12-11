#pragma once
#include <vector>

namespace ecg {

class BiquadFilter {
    private:
        double b0_, b1_, b2_;       //Numerator (feedforward) coefficients
        double a1_, a2_;            //Denominator (feedback) coefficients
        double x1_ = 0.0, x2_ = 0.0; //Previous two inputs
        double y1_ = 0.0, y2_ = 0.0; //Previous two outputs
    public:
        BiquadFilter(double b0, double b1, double b2, double a1, double a2); //Constructor
        static BiquadFilter lowpass(double fc, double fs);           //Designs a lowpass section
        static BiquadFilter highpass(double fc, double fs);          //Designs a highpass section
        static BiquadFilter notch(double f0, double fs, double Q);   //Designs a notch section
        double process(double x);                                    //One sample in, one sample out
        std::vector<double> processAll(const std::vector<double>& x); //Convenience function for a whole record
        void reset();                                                //Clears the history between records
};

} // namespace ecg
