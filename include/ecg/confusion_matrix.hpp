#pragma once
#include <array>
#include <iosfwd>
#include <vector>
#include "ecg/types.hpp"

namespace ecg {
/*counts actual vs. predicted labels and gives per-class recall and precision. 
Accuracy alone would mislead you here, because over 80% of the beats are N.*/
class ConfusionMatrix {
    private:
        static constexpr std::size_t kNumClasses = 5;  //N, S, V, F, Q
        std::array<std::array<int, kNumClasses>, kNumClasses> counts_{};  //[actual][predicted], zero-initialized
    public:
        void add(BeatClass actual, BeatClass predicted);
        void addAll(const std::vector<BeatResult>& results);
        double recall(BeatClass c) const;
        double precision(BeatClass c) const;
        int total() const;
        void print(std::ostream& os) const;  //Prints a formatted table for the README
};

} // namespace ecg
