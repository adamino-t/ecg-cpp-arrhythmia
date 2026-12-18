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

`ECGAnalyzer` owns one `ECGModel` and calls its steps in order. `ECGModel` holds every stage of the pipeline in one class: the biquad filter chain (5 Hz highpass, 15 Hz lowpass, 60 Hz notch), Pan-Tompkins R-peak detection, beat segmentation, feature extraction (RR intervals + PCA of the waveform) and a one-vs-rest logistic regression over the five AAMI classes. `RecordLoader`, `DetectionScorer` and `ConfusionMatrix` sit outside the model: they load the data and score the results. The plain data types in `types.hpp` (`ECGRecord`, `Beat`, `BeatResult`, ...) are what flow between the stages.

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

    class ECGModel {
        -vector~Biquad~ filters_
        -double fs_
        -size_t integrationWindow_
        -size_t refractory_
        -double signalLevel_, noiseLevel_
        -double threshold_
        -size_t lastPeak_
        -double rrAverage_
        -size_t before_, after_
        -size_t matchTolerance_
        -bool usePCA_
        -int nComponents_
        -int downsample_
        -bool pcaFitted_
        -VectorXd pcaMean_
        -MatrixXd components_
        -int kNumClasses = 5$
        -MatrixXd weights_
        -VectorXd bias_
        -double learningRate_
        -int epochs_
        -VectorXd featMean_, featStd_
        -bool trained_
        +ECGModel(double fs, bool usePCA, int nComponents, double learningRate, int epochs)
        +filter(vector~double~ x) vector~double~
        +detectPeaks(vector~double~ filtered) vector~size_t~
        +segment(ECGRecord rec, vector~size_t~ peaks) vector~Beat~
        +fitFeatures(vector~Beat~ beats, vector~ECGRecord~ records)
        +extractFeatures(Beat beat, ECGRecord rec, double averageRR) VectorXd
        +extractAllFeatures(vector~Beat~ beats, vector~ECGRecord~ records) MatrixXd
        +featureDimension() int
        +fitClassifier(MatrixXd X, vector~BeatClass~ y)
        +predictProba(VectorXd x) VectorXd
        +predict(VectorXd x) BeatClass
        +isTrained() bool
        -lowpass(double fc, double fs)$ Biquad
        -highpass(double fc, double fs)$ Biquad
        -notch(double f0, double fs, double Q)$ Biquad
        -processSample(Biquad f, double x)$ double
        -derivative(vector~double~ x) vector~double~
        -square(vector~double~ x)$ vector~double~
        -movingIntegrate(vector~double~ x) vector~double~
        -resetDetector()
        -isBeatSymbol(char symbol)$ bool
        -symbolToClass(char symbol)$ BeatClass
        -waveform(Beat beat, ECGRecord rec) VectorXd
        -sigmoid(double z)$ double
    }

    class Biquad {
        <<struct>>
        +double b0, b1, b2
        +double a1, a2
        +double x1, x2
        +double y1, y2
    }

    class ECGAnalyzer {
        -ECGModel model_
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

    %% Composition: ECGAnalyzer owns the model, the model owns its filter sections
    ECGAnalyzer *-- "1" ECGModel : model_
    ECGModel *-- "1..*" Biquad : filters_

    %% Composition / association between data types
    ECGRecord *-- "0..*" Annotation : annotations
    Beat --> BeatClass : trueLabel
    BeatResult --> BeatClass : predicted, actual

    %% Dependencies: who creates or consumes which data
    RecordLoader ..> ECGRecord : creates
    ECGAnalyzer ..> ECGRecord : uses
    ECGAnalyzer ..> BeatResult : creates
    ECGModel ..> ECGRecord : uses
    ECGModel ..> Beat : creates
    ECGModel ..> BeatClass : predicts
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
