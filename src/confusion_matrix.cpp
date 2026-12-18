// confusion_matrix.cpp - per-class recall and precision
#include "ecg/confusion_matrix.hpp"
#include <iomanip>
#include <ostream>

namespace ecg {

void ConfusionMatrix::add(BeatClass actual, BeatClass predicted) {
    ++counts_[static_cast<std::size_t>(actual)][static_cast<std::size_t>(predicted)];
}

void ConfusionMatrix::addAll(const std::vector<BeatResult>& results) {
    for (const BeatResult& r : results) add(r.actual, r.predicted);
}

//Of the beats that really are class c, how many did we call c?
double ConfusionMatrix::recall(BeatClass c) const {
    std::size_t k = static_cast<std::size_t>(c);
    int rowSum = 0;
    for (std::size_t p = 0; p < kNumClasses; ++p) rowSum += counts_[k][p];
    return rowSum == 0 ? 0.0 : static_cast<double>(counts_[k][k]) / rowSum;
}

//Of the beats we called c, how many really are c?
double ConfusionMatrix::precision(BeatClass c) const {
    std::size_t k = static_cast<std::size_t>(c);
    int colSum = 0;
    for (std::size_t a = 0; a < kNumClasses; ++a) colSum += counts_[a][k];
    return colSum == 0 ? 0.0 : static_cast<double>(counts_[k][k]) / colSum;
}

int ConfusionMatrix::total() const {
    int sum = 0;
    for (const auto& row : counts_)
        for (int v : row) sum += v;
    return sum;
}

void ConfusionMatrix::print(std::ostream& os) const {
    static const char* names[kNumClasses] = {"N", "S", "V", "F", "Q"};
    os << "| actual \\ predicted |";
    for (const char* n : names) os << std::setw(7) << n << " |";
    os << " recall | precision |\n|---|";
    for (std::size_t i = 0; i < kNumClasses + 2; ++i) os << "---|";
    os << '\n';
    for (std::size_t a = 0; a < kNumClasses; ++a) {
        os << "| " << std::setw(18) << names[a] << " |";
        for (std::size_t p = 0; p < kNumClasses; ++p) os << std::setw(7) << counts_[a][p] << " |";
        BeatClass c = static_cast<BeatClass>(a);
        os << std::fixed << std::setprecision(3) << std::setw(7) << recall(c) << " |"
           << std::setw(10) << precision(c) << " |\n";
    }
    os << "\nTotal beats: " << total() << '\n';
}

} // namespace ecg
