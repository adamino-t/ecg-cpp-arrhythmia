// ecg_model.cpp - implementation of ECGModel (filtering, R-peak detection, segmentation, features, classifier)
#include "ecg/ecg_model.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>

namespace ecg {

namespace {
    constexpr double kPi = 3.14159265358979323846;
}

ECGModel::ECGModel(double fs, bool usePCA, int nComponents, double learningRate, int epochs)
    : fs_(fs),
      integrationWindow_(static_cast<std::size_t>(0.150 * fs)),
      refractory_(static_cast<std::size_t>(0.200 * fs)),
      before_(static_cast<std::size_t>(0.250 * fs)),
      after_(static_cast<std::size_t>(0.400 * fs)),
      matchTolerance_(static_cast<std::size_t>(0.150 * fs)),
      usePCA_(usePCA),
      nComponents_(nComponents),
      learningRate_(learningRate),
      epochs_(epochs) {
    //Pan-Tompkins bandpass (5-15 Hz) built from a highpass and a lowpass, then the mains-hum notch
    filters_.push_back(highpass(5.0, fs));
    filters_.push_back(lowpass(15.0, fs));
    filters_.push_back(notch(60.0, fs, 30.0));
}

// ==================================================================== 1) Filtering
// Coefficient formulas from the "Audio EQ Cookbook" (R. Bristow-Johnson). Each design computes
// w0 = 2*pi*f/fs and alpha = sin(w0)/(2Q), then divides everything by a0 so that a0 = 1.

ECGModel::Biquad ECGModel::lowpass(double fc, double fs) {
    double w0 = 2.0 * kPi * fc / fs, c = std::cos(w0), alpha = std::sin(w0) / (2.0 * std::sqrt(0.5));
    double a0 = 1.0 + alpha;
    return Biquad{(1.0 - c) / 2.0 / a0, (1.0 - c) / a0, (1.0 - c) / 2.0 / a0, -2.0 * c / a0, (1.0 - alpha) / a0};
}

ECGModel::Biquad ECGModel::highpass(double fc, double fs) {
    double w0 = 2.0 * kPi * fc / fs, c = std::cos(w0), alpha = std::sin(w0) / (2.0 * std::sqrt(0.5));
    double a0 = 1.0 + alpha;
    return Biquad{(1.0 + c) / 2.0 / a0, -(1.0 + c) / a0, (1.0 + c) / 2.0 / a0, -2.0 * c / a0, (1.0 - alpha) / a0};
}

ECGModel::Biquad ECGModel::notch(double f0, double fs, double Q) {
    double w0 = 2.0 * kPi * f0 / fs, c = std::cos(w0), alpha = std::sin(w0) / (2.0 * Q);
    double a0 = 1.0 + alpha;
    return Biquad{1.0 / a0, -2.0 * c / a0, 1.0 / a0, -2.0 * c / a0, (1.0 - alpha) / a0};
}

//y[n] = b0*x[n] + b1*x[n-1] + b2*x[n-2] - a1*y[n-1] - a2*y[n-2]
double ECGModel::processSample(Biquad& f, double x) {
    double y = f.b0 * x + f.b1 * f.x1 + f.b2 * f.x2 - f.a1 * f.y1 - f.a2 * f.y2;
    f.x2 = f.x1; f.x1 = x;
    f.y2 = f.y1; f.y1 = y;
    return y;
}

std::vector<double> ECGModel::filter(const std::vector<double>& x) {
    for (Biquad& f : filters_) f.x1 = f.x2 = f.y1 = f.y2 = 0.0;   //Fresh history for every record
    std::vector<double> out(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        double y = x[i];
        for (Biquad& f : filters_) y = processSample(f, y);        //Sample by sample, through every section
        out[i] = y;
    }
    return out;
}

// ==================================================================== 2) R-peak detection (Pan-Tompkins)

//Five-point derivative: y[n] = (2x[n] + x[n-1] - x[n-3] - 2x[n-4]) * fs / 8. Emphasizes the steep QRS slopes.
std::vector<double> ECGModel::derivative(const std::vector<double>& x) const {
    std::vector<double> y(x.size(), 0.0);
    for (std::size_t n = 4; n < x.size(); ++n)
        y[n] = (2.0 * x[n] + x[n - 1] - x[n - 3] - 2.0 * x[n - 4]) * fs_ / 8.0;
    return y;
}

//Squaring makes everything positive and boosts large slopes much more than small ones.
std::vector<double> ECGModel::square(const std::vector<double>& x) {
    std::vector<double> y(x.size());
    for (std::size_t n = 0; n < x.size(); ++n) y[n] = x[n] * x[n];
    return y;
}

//Moving average over the last integrationWindow_ samples: turns each QRS into one smooth hump.
std::vector<double> ECGModel::movingIntegrate(const std::vector<double>& x) const {
    std::vector<double> y(x.size());
    double sum = 0.0;
    for (std::size_t n = 0; n < x.size(); ++n) {
        sum += x[n];
        if (n >= integrationWindow_) sum -= x[n - integrationWindow_];
        y[n] = sum / static_cast<double>(integrationWindow_);
    }
    return y;
}

void ECGModel::resetDetector() {
    signalLevel_ = noiseLevel_ = threshold_ = rrAverage_ = 0.0;
    lastPeak_ = 0;
}

std::vector<std::size_t> ECGModel::detectPeaks(const std::vector<double>& filtered) {
    resetDetector();
    std::vector<std::size_t> peaks;
    if (filtered.size() < 3) return peaks;
    const std::vector<double> mwi = movingIntegrate(square(derivative(filtered)));

    //Learning phase: the first 2 seconds give starting values for the signal and noise levels
    std::size_t learn = std::min(mwi.size(), static_cast<std::size_t>(2.0 * fs_));
    double maxValue = 0.0, sum = 0.0;
    for (std::size_t i = 0; i < learn; ++i) { maxValue = std::max(maxValue, mwi[i]); sum += mwi[i]; }
    signalLevel_ = maxValue / 3.0;
    noiseLevel_ = sum / static_cast<double>(learn) / 2.0;
    threshold_ = noiseLevel_ + 0.25 * (signalLevel_ - noiseLevel_);

    //Accepting a peak: the hump in mwi lags the real R-wave, so look back one window in the
    //filtered signal for the largest deflection, which is the R-peak itself.
    auto accept = [&](std::size_t i, double value, double weight) {
        std::size_t from = i >= integrationWindow_ ? i - integrationWindow_ : 0;
        std::size_t r = from;
        for (std::size_t k = from; k <= i; ++k)
            if (std::abs(filtered[k]) > std::abs(filtered[r])) r = k;
        if (!peaks.empty()) {
            double rr = static_cast<double>(i - lastPeak_);
            rrAverage_ = rrAverage_ == 0.0 ? rr : 0.875 * rrAverage_ + 0.125 * rr;
        }
        if (peaks.empty() || r > peaks.back()) peaks.push_back(r);
        lastPeak_ = i;
        signalLevel_ = weight * value + (1.0 - weight) * signalLevel_;
    };

    double bestNoise = 0.0;         //Biggest rejected hump since the last beat, kept for search-back
    std::size_t bestNoiseIndex = 0;
    for (std::size_t i = 1; i + 1 < mwi.size(); ++i) {
        if (!(mwi[i] > mwi[i - 1] && mwi[i] >= mwi[i + 1])) continue;   //Only look at local maxima
        double value = mwi[i];
        bool tooClose = !peaks.empty() && i < lastPeak_ + refractory_;

        if (value > threshold_ && !tooClose) {
            accept(i, value, 0.125);                        //A beat
            bestNoise = 0.0;
        } else {
            noiseLevel_ = 0.125 * value + 0.875 * noiseLevel_;   //Noise (a T-wave, artifact...)
            if (!tooClose && value > bestNoise) { bestNoise = value; bestNoiseIndex = i; }
        }

        //Search-back: if no beat for 1.66 average RR intervals, we probably missed one.
        //Take the biggest rejected hump if it clears half the threshold.
        if (!peaks.empty() && rrAverage_ > 0.0 && static_cast<double>(i - lastPeak_) > 1.66 * rrAverage_
            && bestNoise > 0.5 * threshold_) {
            accept(bestNoiseIndex, bestNoise, 0.25);
            bestNoise = 0.0;
        }
        threshold_ = noiseLevel_ + 0.25 * (signalLevel_ - noiseLevel_);
    }
    return peaks;
}

// -------------------------------------------------------------------- Streaming
// The same detector as detectPeaks(), fed one sample at a time. Every formula and every comparison
// is the one above, in the same order, so the R-peaks come out identical to the batch ones.
//Feature 2: Streaming Mode
void ECGModel::startStream() {
    for (Biquad& f : filters_) f.x1 = f.x2 = f.y1 = f.y2 = 0.0;
    resetDetector();
    n_ = 0;
    filtRing_.assign(std::max<std::size_t>(integrationWindow_ + 2, 5), 0.0);   //x[n-W-1..n] covers both uses
    sqRing_.assign(integrationWindow_, 0.0);
    mwiSum_ = mwi1_ = mwi2_ = 0.0;
    learning_ = true;
    learnLength_ = static_cast<std::size_t>(2.0 * fs_);
    learnMax_ = learnSum_ = 0.0;
    learnCandidates_.clear();
    havePeak_ = false;
    lastR_ = 0;
    bestNoise_ = 0.0;
    bestNoiseIndex_ = bestNoiseR_ = 0;
    pending_.clear();
}

//The accept() lookback of detectPeaks(): the largest |filtered| between i - W and i. Must run while
//that window is still in filtRing_, i.e. when sample i + 1 arrives.
std::size_t ECGModel::findR(std::size_t i) const {
    const std::size_t L = filtRing_.size();
    std::size_t from = i >= integrationWindow_ ? i - integrationWindow_ : 0;
    std::size_t r = from;
    for (std::size_t k = from; k <= i; ++k)
        if (std::abs(filtRing_[k % L]) > std::abs(filtRing_[r % L])) r = k;
    return r;
}

//The bookkeeping half of accept(): R is already known, so this needs no signal at all
void ECGModel::acceptBeat(std::size_t i, std::size_t r, double value, double weight) {
    if (havePeak_) {
        double rr = static_cast<double>(i - lastPeak_);
        rrAverage_ = rrAverage_ == 0.0 ? rr : 0.875 * rrAverage_ + 0.125 * rr;
    }
    if (!havePeak_ || r > lastR_) { pending_.push_back(r); lastR_ = r; havePeak_ = true; }
    lastPeak_ = i;
    signalLevel_ = weight * value + (1.0 - weight) * signalLevel_;
}

//The body of the detectPeaks() scan loop, for one local maximum at index i
void ECGModel::decide(std::size_t i, double value, std::size_t r) {
    bool tooClose = havePeak_ && i < lastPeak_ + refractory_;
    if (value > threshold_ && !tooClose) {
        acceptBeat(i, r, value, 0.125);
        bestNoise_ = 0.0;
    } else {
        noiseLevel_ = 0.125 * value + 0.875 * noiseLevel_;
        //Remember where this hump's R-peak is now: by search-back time its window is long gone from the buffer
        if (!tooClose && value > bestNoise_) { bestNoise_ = value; bestNoiseIndex_ = i; bestNoiseR_ = r; }
    }
    if (havePeak_ && rrAverage_ > 0.0 && static_cast<double>(i - lastPeak_) > 1.66 * rrAverage_
        && bestNoise_ > 0.5 * threshold_) {
        acceptBeat(bestNoiseIndex_, bestNoiseR_, bestNoise_, 0.25);
        bestNoise_ = 0.0;
    }
    threshold_ = noiseLevel_ + 0.25 * (signalLevel_ - noiseLevel_);
}

bool ECGModel::pushSample(double x, std::size_t& rPeak) {
    const std::size_t n = n_++;
    const std::size_t L = filtRing_.size(), W = integrationWindow_;

    //1) Filter: the biquads already keep their own history
    double y = x;
    for (Biquad& f : filters_) y = processSample(f, y);
    filtRing_[n % L] = y;

    //2) Derivative (zero for the first 4 samples, like the batch version)
    double d = 0.0;
    if (n >= 4)
        d = (2.0 * y + filtRing_[(n - 1) % L] - filtRing_[(n - 3) % L] - 2.0 * filtRing_[(n - 4) % L]) * fs_ / 8.0;

    //3) Square, 4) moving integration: add the new value, subtract the one W samples back
    double s = d * d;
    double old = sqRing_[n % W];   //x[n - W], about to be overwritten
    mwiSum_ += s;
    if (n >= W) mwiSum_ -= old;
    sqRing_[n % W] = s;
    double m = mwiSum_ / static_cast<double>(W);

    if (n < learnLength_) { learnMax_ = std::max(learnMax_, m); learnSum_ += m; }

    //5) Peak check, one sample late: now that mwi[n] is known, decide about i = n - 1
    if (n >= 2 && mwi1_ > mwi2_ && mwi1_ >= m) {
        std::size_t i = n - 1;
        std::size_t r = findR(i);
        if (learning_) learnCandidates_.push_back({i, mwi1_, r});
        else decide(i, mwi1_, r);
    }
    mwi2_ = mwi1_;
    mwi1_ = m;

    //End of the learning phase: set the starting levels as detectPeaks() does, then replay what was seen
    if (learning_ && n + 1 == learnLength_) {
        signalLevel_ = learnMax_ / 3.0;
        noiseLevel_ = learnSum_ / static_cast<double>(learnLength_) / 2.0;
        threshold_ = noiseLevel_ + 0.25 * (signalLevel_ - noiseLevel_);
        for (const Candidate& c : learnCandidates_) decide(c.i, c.value, c.r);
        learnCandidates_.clear();
        learnCandidates_.shrink_to_fit();
        learning_ = false;
    }

    if (pending_.empty()) return false;
    rPeak = pending_.front();
    pending_.pop_front();
    return true;
}

double ECGModel::heartRate(const std::vector<std::size_t>& peaks, double fs) {
    if (peaks.size() < 2) return 0.0;                   // No intervals to average

    double sum = 0.0;
    for (std::size_t i = 1; i < peaks.size(); ++i) {
        sum += static_cast<double>(peaks[i] - peaks[i - 1]);   // One RR interval, in samples
    }
    double averageRR = sum / static_cast<double>(peaks.size() - 1);  // n peaks -> n-1 intervals

    return 60.0 * fs / averageRR;
}

double ECGModel::sdnn(const std::vector<std::size_t>& peaks, double fs) {
    if (peaks.size() < 2) return 0.0;                   // No intervals

    const double n = static_cast<double>(peaks.size() - 1);    // Number of RR intervals
    double sum = 0.0;
    for (std::size_t i = 1; i < peaks.size(); ++i)
        sum += 1000.0 * static_cast<double>(peaks[i] - peaks[i - 1]) / fs;   // RR in ms
    const double mean = sum / n;

    double sq = 0.0;
    for (std::size_t i = 1; i < peaks.size(); ++i) {
        double rr = 1000.0 * static_cast<double>(peaks[i] - peaks[i - 1]) / fs;
        sq += (rr - mean) * (rr - mean);
    }
    return std::sqrt(sq / n);
}

double ECGModel::rmssd(const std::vector<std::size_t>& peaks, double fs) {
    if (peaks.size() < 3) return 0.0;                   // Need 2 intervals for one difference

    double sum = 0.0;
    for (std::size_t i = 2; i < peaks.size(); ++i) {
        double rr1 = 1000.0 * static_cast<double>(peaks[i - 1] - peaks[i - 2]) / fs;
        double rr2 = 1000.0 * static_cast<double>(peaks[i] - peaks[i - 1]) / fs;
        sum += (rr2 - rr1) * (rr2 - rr1);
    }
    return std::sqrt(sum / static_cast<double>(peaks.size() - 2));   // n peaks -> n-2 differences
}

std::size_t ECGModel::streamStateBytes() const {
    std::size_t bytes = filters_.size() * 4 * sizeof(double)                      //Biquad histories
                      + (filtRing_.size() + sqRing_.size()) * sizeof(double)       //Ring buffers
                      + learnCandidates_.capacity() * sizeof(Candidate)            //Only during learning
                      + pending_.size() * sizeof(std::size_t);
    bytes += 10 * sizeof(double) + 6 * sizeof(std::size_t) + 2 * sizeof(bool);   //Scalars (levels, sums, indices)
    return bytes;
}

// ==================================================================== 3) Segmentation

bool ECGModel::isBeatSymbol(char s) {
    static const std::string beats = "NLRBAaJSVrFejnE/fQ";
    return beats.find(s) != std::string::npos;
}

//AAMI grouping of the MIT-BIH beat symbols
BeatClass ECGModel::symbolToClass(char s) {
    switch (s) {
        case 'N': case 'L': case 'R': case 'B': case 'e': case 'j': return BeatClass::N;
        case 'A': case 'a': case 'J': case 'S': case 'n':           return BeatClass::S;
        case 'V': case 'E': case 'r':                               return BeatClass::V;
        case 'F':                                                   return BeatClass::F;
        default:                                                    return BeatClass::Q;  // '/', 'f', 'Q'
    }
}

std::vector<Beat> ECGModel::segment(const ECGRecord& rec, const std::vector<std::size_t>& peaks) const {
    //Only beat annotations can label a beat (not rhythm changes, noise markers...)
    std::vector<Annotation> truth;
    for (const Annotation& a : rec.annotations)
        if (isBeatSymbol(a.symbol)) truth.push_back(a);

    std::vector<Beat> beats;
    //Start at 1 and stop one early: the first and last peak have no RR on one side
    for (std::size_t p = 1; p + 1 < peaks.size(); ++p) {
        std::size_t r = peaks[p];
        if (r < before_ || r + after_ > rec.signal.size()) continue;   //Window would fall off the record

        //Nearest annotation: the first one at or after r, or the one just before it
        auto it = std::lower_bound(truth.begin(), truth.end(), r,
                                   [](const Annotation& a, std::size_t s) { return a.sample < s; });
        const Annotation* best = nullptr;
        std::size_t bestDist = matchTolerance_ + 1;
        if (it != truth.end() && it->sample - r < bestDist) { best = &*it; bestDist = it->sample - r; }
        if (it != truth.begin() && r - std::prev(it)->sample < bestDist) { best = &*std::prev(it); }
        if (!best) continue;   //No annotation close enough: a false detection, skip it

        Beat b;
        b.recordId = rec.id;
        b.rPeak = r;
        b.start = r - before_;
        b.end = r + after_;
        b.rrPrev = static_cast<double>(r - peaks[p - 1]) / fs_;   //Seconds
        b.rrNext = static_cast<double>(peaks[p + 1] - r) / fs_;
        b.trueLabel = symbolToClass(best->symbol);
        beats.push_back(b);
    }
    return beats;
}

// ==================================================================== 4) Features

Eigen::VectorXd ECGModel::waveform(const Beat& beat, const ECGRecord& rec) const {
    Eigen::VectorXd w(static_cast<Eigen::Index>(beat.end - beat.start));
    for (std::size_t i = beat.start; i < beat.end; ++i) w(static_cast<Eigen::Index>(i - beat.start)) = rec.signal[i];
    return w.array() - w.mean();   //Remove the baseline so only the shape is left
}

void ECGModel::fitFeatures(const std::vector<Beat>& beats, const std::vector<ECGRecord>& records) {
    if (!usePCA_) { pcaFitted_ = true; return; }
    if (beats.empty()) throw std::runtime_error("fitFeatures: no beats");

    std::map<std::string, const ECGRecord*> byId;
    for (const ECGRecord& r : records) byId[r.id] = &r;

    //At most ~10000 beats are enough to estimate the covariance
    std::size_t stride = std::max<std::size_t>(1, beats.size() / 10000);
    std::vector<Eigen::VectorXd> rows;
    for (std::size_t i = 0; i < beats.size(); i += stride)
        rows.push_back(waveform(beats[i], *byId.at(beats[i].recordId)));

    Eigen::MatrixXd W(static_cast<Eigen::Index>(rows.size()), rows[0].size());
    for (std::size_t i = 0; i < rows.size(); ++i) W.row(static_cast<Eigen::Index>(i)) = rows[i].transpose();

    pcaMean_ = W.colwise().mean().transpose();
    Eigen::MatrixXd centered = W.rowwise() - pcaMean_.transpose();
    Eigen::MatrixXd cov = centered.transpose() * centered / static_cast<double>(W.rows() - 1);

    //Eigenvalues come out in increasing order, so the top components are the last columns
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(cov);
    components_ = solver.eigenvectors().rightCols(nComponents_).rowwise().reverse();
    pcaFitted_ = true;
}

//[rrPrev, rrNext, rrPrev / averageRR, rrNext / averageRR, waveform part...]
Eigen::VectorXd ECGModel::extractFeatures(const Beat& beat, const ECGRecord& rec, double averageRR) const {
    if (!pcaFitted_) throw std::runtime_error("extractFeatures: call fitFeatures() first");
    Eigen::VectorXd w = waveform(beat, rec);
    Eigen::VectorXd shape;
    if (usePCA_) {
        shape = components_.transpose() * (w - pcaMean_);
    } else {
        shape.resize((w.size() + downsample_ - 1) / downsample_);
        for (Eigen::Index i = 0; i < shape.size(); ++i) shape(i) = w(i * downsample_);
    }
    Eigen::VectorXd f(4 + shape.size());
    f << beat.rrPrev, beat.rrNext, beat.rrPrev / averageRR, beat.rrNext / averageRR, shape;
    return f;
}

Eigen::MatrixXd ECGModel::extractAllFeatures(const std::vector<Beat>& beats, const std::vector<ECGRecord>& records) const {
    std::map<std::string, const ECGRecord*> byId;
    for (const ECGRecord& r : records) byId[r.id] = &r;

    //The average RR of each record, used to tell an early beat from a generally fast heart
    std::map<std::string, std::pair<double, int>> rrSum;
    for (const Beat& b : beats) { rrSum[b.recordId].first += b.rrPrev; rrSum[b.recordId].second += 1; }

    Eigen::MatrixXd X(static_cast<Eigen::Index>(beats.size()), featureDimension());
    for (std::size_t i = 0; i < beats.size(); ++i) {
        const auto& [sum, count] = rrSum[beats[i].recordId];
        X.row(static_cast<Eigen::Index>(i)) =
            extractFeatures(beats[i], *byId.at(beats[i].recordId), sum / count).transpose();
    }
    return X;
}

int ECGModel::featureDimension() const {
    int length = static_cast<int>(before_ + after_);
    return 4 + (usePCA_ ? nComponents_ : (length + downsample_ - 1) / downsample_);
}

// ==================================================================== 5) Classifier
// One-vs-rest: one logistic regression per class ("is it class c or not?"), all trained together.
// Abnormal beats are rare, so each sample is weighted so that both sides of every model count equally.

double ECGModel::sigmoid(double z) { return 1.0 / (1.0 + std::exp(-z)); }

void ECGModel::fitClassifier(const Eigen::MatrixXd& X, const std::vector<BeatClass>& y) {
    const Eigen::Index n = X.rows(), d = X.cols();
    if (n == 0 || static_cast<std::size_t>(n) != y.size()) throw std::runtime_error("fitClassifier: bad input");

    //Standardize every feature to mean 0, std 1, so one learning rate suits them all
    featMean_ = X.colwise().mean().transpose();
    featStd_ = ((X.rowwise() - featMean_.transpose()).array().square().colwise().sum() / static_cast<double>(n)).sqrt();
    featStd_ = featStd_.unaryExpr([](double s) { return s > 1e-12 ? s : 1.0; });
    Eigen::MatrixXd Xn = (X.rowwise() - featMean_.transpose()).array().rowwise() / featStd_.transpose().array();

    //Y(i,c) = 1 if beat i is class c. SW(i,c) = weight of beat i in model c.
    Eigen::MatrixXd Y = Eigen::MatrixXd::Zero(n, kNumClasses);
    for (Eigen::Index i = 0; i < n; ++i) Y(i, static_cast<int>(y[static_cast<std::size_t>(i)])) = 1.0;
    Eigen::VectorXd positives = Y.colwise().sum().transpose();
    Eigen::MatrixXd SW(n, kNumClasses);
    for (int c = 0; c < kNumClasses; ++c) {
        double pos = positives(c), neg = static_cast<double>(n) - pos;
        double wPos = pos > 0 ? n / (2.0 * pos) : 0.0;
        double wNeg = neg > 0 ? n / (2.0 * neg) : 0.0;
        SW.col(c) = (Y.col(c).array() * wPos + (1.0 - Y.col(c).array()) * wNeg).matrix();
    }

    //Full-batch gradient descent on the weighted log-loss
    weights_ = Eigen::MatrixXd::Zero(kNumClasses, d);
    bias_ = Eigen::VectorXd::Zero(kNumClasses);
    for (int epoch = 0; epoch < epochs_; ++epoch) {
        Eigen::MatrixXd Z = (Xn * weights_.transpose()).rowwise() + bias_.transpose();
        Eigen::MatrixXd P = Z.unaryExpr([](double z) { return sigmoid(z); });
        Eigen::MatrixXd E = (P - Y).cwiseProduct(SW);   //Weighted error, n x K
        weights_ -= learningRate_ * (E.transpose() * Xn) / static_cast<double>(n);
        bias_ -= learningRate_ * E.colwise().sum().transpose() / static_cast<double>(n);
    }
    trained_ = true;
}

Eigen::VectorXd ECGModel::predictProba(const Eigen::VectorXd& x) const {
    if (!trained_) throw std::runtime_error("predictProba: model is not trained");
    Eigen::VectorXd xn = (x - featMean_).cwiseQuotient(featStd_);
    Eigen::VectorXd z = weights_ * xn + bias_;
    return z.unaryExpr([](double v) { return sigmoid(v); });
}

BeatClass ECGModel::predict(const Eigen::VectorXd& x) const {
    Eigen::Index best;
    predictProba(x).maxCoeff(&best);
    return static_cast<BeatClass>(best);
}

bool ECGModel::isTrained() const { return trained_; }

} // namespace ecg
