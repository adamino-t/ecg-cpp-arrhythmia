#pragma once
#include <filesystem>
#include <string>
#include <vector>
#include "ecg/types.hpp"

namespace ecg {

class RecordLoader {
public:
    explicit RecordLoader(std::filesystem::path dataDir);

    // Reads <id>_signal.csv and <id>_annotations.csv, validates, returns a record.
    ECGRecord load(const std::string& id) const;

    // Writes one column of values, for plotting raw vs. filtered signals.
    static void writeCsv(const std::filesystem::path& out,
                         const std::vector<double>& values);

private:
    std::filesystem::path dataDir_;

    std::vector<double> readSignal(const std::filesystem::path& file) const;
    std::vector<Annotation> readAnnotations(const std::filesystem::path& file) const;
};

} // namespace ecg
