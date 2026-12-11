# ECG-CPP

ECG heartbeat detection and classification pipeline written in pure C++, built on the MIT-BIH Arrhythmia Database from PhysioNet. 
The pipeline reads raw WFDB records, filters the signal with a bandpass filter and a 60 Hz notch, and detects R-peaks with the Pan-Tompkins algorithm. 
Each detected beat is segmented and turned into features such as RR intervals and waveform shape, and a logistic regression classifier labels it as 
normal or abnormal. Models are evaluated with a patient-wise train/test split and reported with per-class recall rather than accuracy alone, since 
abnormal beats are rare. The project is written in C++ because real-time wearable and embedded medical devices run on C/C++, and it is designed to be 
ported to a microcontroller with an ECG front end in a later phase.

## Class Diagram

The diagrams below are kept in step with the headers in `include/`. Types are written without the `std::` / `Eigen::` prefixes for readability.

### Pipeline (`namespace ecg`)

`ECGAnalyzer` owns every stage of the pipeline. The plain data types in `types.hpp` (`ECGRecord`, `Beat`, `BeatResult`, ...) are what flow between the stages.

```mermaid
classDiagram
    direction LR

    class BeatClass {
        <<enumeration>>
        N
        S
        V
        F
        Q
    }

    class Annotation {
        <<struct>>
        +size_t sample
        +char symbol
    }

    class ECGRecord {
        <<struct>>
        +string id
        +double fs = 360.0
        +vector~double~ signal
        +vector~Annotation~ annotations
    }

    class Beat {
        <<struct>>
        +string recordId
        +size_t rPeak
        +size_t start
        +size_t end
        +double rrPrev
        +double rrNext
        +BeatClass trueLabel
    }

    class BeatResult {
        <<struct>>
        +string recordId
        +size_t rPeak
        +BeatClass predicted
        +BeatClass actual
    }

    class RecordLoader {
        -path dataDir_
        +RecordLoader(path dataDir)
        +load(string id) ECGRecord
        +writeCsv(path out, vector~double~ values)$
        -readSignal(path file) vector~double~
        -readAnnotations(path file) vector~Annotation~
    }

    class BiquadFilter {
        -double b0_, b1_, b2_
        -double a1_, a2_
        -double x1_, x2_
        -double y1_, y2_
        +BiquadFilter(double b0, double b1, double b2, double a1, double a2)
        +lowpass(double fc, double fs)$ BiquadFilter
        +highpass(double fc, double fs)$ BiquadFilter
        +notch(double f0, double fs, double Q)$ BiquadFilter
        +process(double x) double
        +processAll(vector~double~ x) vector~double~
        +reset()
    }

    class RPeakDetector {
        -double fs_
        -size_t integrationWindow_
        -size_t refractory_
        -double signalLevel_, noiseLevel_
        -double threshold_
        -size_t lastPeak_
        +RPeakDetector(double fs)
        +detect(vector~double~ filtered) vector~size_t~
        +reset()
        -derivative(vector~double~ x) vector~double~
        -square(vector~double~ x)$ vector~double~
        -movingIntegrate(vector~double~ x) vector~double~
    }

    class BeatSegmenter {
        -double fs_
        -size_t before_, after_
        -size_t matchTolerance_
        +BeatSegmenter(double fs, size_t before, size_t after)
        +segment(ECGRecord rec, vector~size_t~ peaks) vector~Beat~
    }

    class FeatureExtractor {
        -bool usePCA_
        -int nComponents_
        -bool pcaFitted_
        -VectorXd mean_
        -MatrixXd components_
        +FeatureExtractor(bool usePCA, int nComponents)
        +fit(vector~Beat~ beats, vector~ECGRecord~ records)
        +extract(Beat beat, ECGRecord rec) VectorXd
        +extractAll(vector~Beat~ beats, vector~ECGRecord~ records) MatrixXd
        +dimension() int
    }

    class LogisticRegression {
        -VectorXd weights_
        -double bias_
        -double learningRate_
        -int epochs_
        -VectorXd featMean_, featStd_
        -bool trained_
        +LogisticRegression(double learningRate, int epochs)
        +fit(MatrixXd X, vector~int~ y)
        +predictProba(VectorXd x) double
        +predict(VectorXd x, double threshold) int
        +isTrained() bool
        -sigmoid(double z)$ double
    }

    class ECGAnalyzer {
        -double fs_
        -vector~BiquadFilter~ filters_
        -RPeakDetector detector_
        -BeatSegmenter segmenter_
        -FeatureExtractor features_
        -LogisticRegression model_
        +ECGAnalyzer(double fs)
        +preprocess(ECGRecord rec) vector~double~
        +detectPeaks(ECGRecord rec) vector~size_t~
        +train(vector~ECGRecord~ trainRecords)
        +analyze(ECGRecord rec) vector~BeatResult~
    }

    class DetectionScorer {
        -size_t tolerance_
        -size_t tp_, fp_, fn_
        +DetectionScorer(size_t toleranceSamples)
        +score(vector~size_t~ detected, vector~Annotation~ truth)
        +sensitivity() double
        +ppv() double
    }

    class ConfusionMatrix {
        -size_t kNumClasses = 5$
        -array~array~int~~ counts_
        +add(BeatClass actual, BeatClass predicted)
        +addAll(vector~BeatResult~ results)
        +recall(BeatClass c) double
        +precision(BeatClass c) double
        +total() int
        +print(ostream os)
    }

    %% Composition: ECGAnalyzer owns the pipeline stages
    ECGAnalyzer *-- "1..*" BiquadFilter : filters_
    ECGAnalyzer *-- "1" RPeakDetector : detector_
    ECGAnalyzer *-- "1" BeatSegmenter : segmenter_
    ECGAnalyzer *-- "1" FeatureExtractor : features_
    ECGAnalyzer *-- "1" LogisticRegression : model_

    %% Composition / association between data types
    ECGRecord *-- "0..*" Annotation : annotations
    Beat --> BeatClass : trueLabel
    BeatResult --> BeatClass : predicted, actual

    %% Dependencies: who creates or consumes which data
    RecordLoader ..> ECGRecord : creates
    ECGAnalyzer ..> ECGRecord : uses
    ECGAnalyzer ..> BeatResult : creates
    BeatSegmenter ..> ECGRecord : uses
    BeatSegmenter ..> Beat : creates
    FeatureExtractor ..> Beat : uses
    FeatureExtractor ..> ECGRecord : uses
    DetectionScorer ..> Annotation : uses
    ConfusionMatrix ..> BeatResult : uses
    ConfusionMatrix ..> BeatClass : uses
```

### WFDB reader (`namespace wfdb`)

Used only by the `wfdb_to_csv` converter, which turns raw PhysioNet records into the CSVs that `RecordLoader` reads. The free functions in `wfdb.hpp` are grouped under a `<<namespace>>` box.

```mermaid
classDiagram
    direction LR

    class SignalInfo {
        <<struct>>
        +string name
        +int format
        +double gain
        +int baseline
        +string units
        +int adcResolution
        +int adcZero
        +int initialValue
        +int checkSum
        +bool has_initial_value
        +bool has_checksum
        +string description
    }

    class Header {
        <<struct>>
        +string record_name
        +int num_signals
        +double sampling_frequency
        +long num_samples
        +vector~SignalInfo~ signals
        +vector~string~ comments
    }

    class Record {
        <<struct>>
        +Header header
        +vector~vector~int~~ adc
        +vector~string~ warnings
        +length() long
        +is_valid(int signal, long i) bool
        +physical(int signal, long i) double
    }

    class Annotation {
        <<struct>>
        +long sample
        +int code
        +string symbol
        +int subtype
        +int channel
        +int num
        +string aux
    }

    class wfdb {
        <<namespace>>
        +read_header(string hea_path)$ Header
        +read_record(string dir, string name)$ Record
        +read_annotations(string path)$ vector~Annotation~
        +code_to_symbol(int code)$ string
        +is_beat(string symbol)$ bool
    }

    Record *-- "1" Header : header
    Header *-- "1..*" SignalInfo : signals
    wfdb ..> Header : creates
    wfdb ..> Record : creates
    wfdb ..> Annotation : creates
```
