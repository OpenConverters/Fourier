// Definitions of fourier::Signals (fourier/Signals.h).
//
// Include this file in ONE source file of the consumer, after the header that generates its PEAS types, and instantiate:
//
//     #include <fourier/Signals.ipp>
//     template class fourier::Signals<MyTypes>;
//
// Kept C++17-compatible: Kirchhoff builds at C++17, MKF at C++23.
#pragma once

#include "fourier/Signals.h"
#include "fourier/NumberFormat.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <limits>
#include <list>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fourier {

namespace {

// A quantity with an SI prefix and three significant figures, for messages ("20 us", "100 kHz").
std::string si_quantity(double value, const std::string& unit) {
    static const std::pair<double, const char*> prefixes[] = {{1e9, "G"}, {1e6, "M"}, {1e3, "k"}, {1, ""}, {1e-3, "m"}, {1e-6, "u"}, {1e-9, "n"}, {1e-12, "p"}};
    std::ostringstream text;
    text << std::setprecision(3);
    if (!std::isfinite(value) || value == 0) {
        text << value << " " << unit;
        return text.str();
    }
    for (const auto& [scale, prefix] : prefixes) {
        if (std::fabs(value) >= scale * 0.9995) {
            text << value / scale << " " << prefix << unit;
            return text.str();
        }
    }
    text << value / 1e-12 << " p" << unit;
    return text.str();
}

// No <numbers>/std::lerp: C++17.
constexpr double kWaveformPi = 3.14159265358979323846264338327950288;
inline double kWaveformLerp(double a, double b, double t) { return a + t * (b - a); }

// ---------------------------------------------------------------------------
// Memos of the pure waveform-processing entry points (compress_waveform,
// calculate_basic_processed_data, calculate_harmonics_data).
//
// A solve that iterates on one excitation hands these the very same samples
// again and again: the turns solve on a line-cycle PFC record compresses the
// same 16384-sample magnetizing current once per DC-bias evaluation, and
// re-evaluates the same turn count several times, re-labelling and
// re-transforming identical flux densities. Each memo returns the stored result
// only for an input that is bit for bit the one it was computed from: every
// field of the Waveform (data, time, number of periods, ancillary label) and
// every other argument, compared bitwise (memcmp), so a -0.0 or a NaN payload
// is a different key. These functions read nothing but their arguments, so that
// key is everything their result depends on. Per thread (thread_local), bounded
// in entries and bytes, most recent first; a throwing call stores nothing.
// ---------------------------------------------------------------------------
bool same_bits(const std::vector<double>& a, const std::vector<double>& b) {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

bool same_bits(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

bool same_bits(const std::optional<double>& a, const std::optional<double>& b) {
    return a.has_value() == b.has_value() && (!a || same_bits(*a, *b));
}

// Most-recent-first list of (arguments, result), indexed by a hash of the waveform's bits so that a memo of
// thousands of entries (the switching cycles of a line-cycle record) finds an entry without scanning them all.
// The hash only selects candidates: an entry is returned only when match() holds, the full bitwise comparison.
// Entry needs: bytes, value; match() tells it is the call's.
template <typename Entry>
struct WaveformMemo {
    size_t maximumEntries;
    size_t maximumBytes;
    std::list<std::pair<size_t, Entry>> entries;  // (hash, entry), most recent first
    std::unordered_multimap<size_t, typename std::list<std::pair<size_t, Entry>>::iterator> index;
    size_t bytes = 0;

    WaveformMemo(size_t entriesBound, size_t bytesBound) : maximumEntries(entriesBound), maximumBytes(bytesBound) {}

    template <typename Match>
    const Entry* find(size_t hash, Match&& match) {
        auto [first, last] = index.equal_range(hash);
        for (auto candidate = first; candidate != last; ++candidate) {
            if (match(candidate->second->second)) {
                entries.splice(entries.begin(), entries, candidate->second);
                return &entries.front().second;
            }
        }
        return nullptr;
    }

    void insert(size_t hash, Entry entry) {
        if (entry.bytes > maximumBytes) {
            return;
        }
        bytes += entry.bytes;
        entries.emplace_front(hash, std::move(entry));
        index.emplace(hash, entries.begin());
        while (entries.size() > maximumEntries || bytes > maximumBytes) {
            auto oldest = std::prev(entries.end());
            auto [first, last] = index.equal_range(oldest->first);
            for (auto candidate = first; candidate != last; ++candidate) {
                if (candidate->second == oldest) {
                    index.erase(candidate);
                    break;
                }
            }
            bytes -= oldest->second.bytes;
            entries.erase(oldest);
        }
    }
};

// Set while calculate_basic_processed_data compresses its own input: that input missed the basic memo,
// so its compressed copy is not worth a second memo (storing it copied the record twice).
thread_local bool compressMemoBypassed = false;

// 16 MB per memo and thread: a few dozen 16k-sample line-cycle records, thousands of 128-sample periods.
constexpr size_t kWaveformMemoBytes = size_t(16) << 20;

// Entry bound of the memos that see every switching cycle of a line-cycle record (1077 for a 650 W PFC).
constexpr size_t kWaveformMemoCycleEntries = 8192;

} // namespace

// The internals of Signals<Types>: its memos and the steps its public functions share.
template <class Types>
struct SignalsHelpers {
    using Waveform = typename Types::Waveform;
    using ProcessedWaveform = typename Types::ProcessedWaveform;
    using Harmonics = typename Types::Harmonics;
    using SignalDescriptor = typename Types::SignalDescriptor;
    using OperatingPointExcitation = typename Types::OperatingPointExcitation;
    using WaveformLabel = typename Types::WaveformLabel;

    static size_t waveform_bytes(const Waveform& waveform) {
        return sizeof(Waveform) + waveform.get_data().size() * sizeof(double) +
               (waveform.get_time() ? waveform.get_time()->size() * sizeof(double) : 0);
    }

    // The whole of a Waveform as a memo key.
    struct WaveformKey {
        std::vector<double> data;
        std::optional<std::vector<double>> time;
        std::optional<int64_t> numberPeriods;
        std::optional<WaveformLabel> ancillaryLabel;

        explicit WaveformKey(const Waveform& waveform)
            : data(waveform.get_data()), time(waveform.get_time()), numberPeriods(waveform.get_number_periods()),
              ancillaryLabel(waveform.get_ancillary_label()) {}

        bool matches(const Waveform& waveform) const {
            if (numberPeriods != waveform.get_number_periods() || ancillaryLabel != waveform.get_ancillary_label()) {
                return false;
            }
            // The data by reference first: it tells almost every miss apart. get_time() returns a copy.
            if (!same_bits(data, waveform.get_data())) {
                return false;
            }
            const auto otherTime = waveform.get_time();
            return time.has_value() == otherTime.has_value() && (!time || same_bits(*time, *otherTime));
        }

        size_t bytes() const {
            return sizeof(WaveformKey) + data.size() * sizeof(double) + (time ? time->size() * sizeof(double) : 0);
        }
    };

    static bool same_key(const std::optional<WaveformKey>& key, const std::optional<Waveform>& waveform) {
        return key.has_value() == waveform.has_value() && (!key || key->matches(*waveform));
    }

    // A hash of a Waveform's data bits, for WaveformMemo's index only.
    static size_t waveform_bits_hash(const Waveform& waveform) {
        std::uint64_t hash = 0x9e3779b97f4a7c15ULL;
        auto mix = [&hash](const std::vector<double>& values) {
            hash ^= values.size() + 0x632be59bd9b4e019ULL + (hash << 6) + (hash >> 2);
            // At most 256 evenly strided samples: the hash only picks candidates, and a 16k-sample record must not
            // cost a full pass per lookup.
            const size_t stride = values.size() > 256 ? values.size() / 256 : 1;
            for (size_t index = 0; index < values.size(); index += stride) {
                std::uint64_t bits;
                std::memcpy(&bits, &values[index], sizeof(bits));
                hash = (hash ^ bits) * 0x100000001b3ULL;
                hash ^= hash >> 29;
            }
        };
        mix(waveform.get_data());  // the data alone: get_time() returns a copy, and match() compares the time anyway
        return static_cast<size_t>(hash);
    }

    struct CompressEntry {
        WaveformKey waveform;
        std::optional<double> frequency;
        Waveform value;
        size_t bytes;
    };

    struct BasicProcessedEntry {
        WaveformKey waveform;
        size_t numberPointsSampledWaveforms;
        std::optional<WaveformKey> givenWaveform;
        ProcessedWaveform value;
        size_t bytes;
    };

    struct HarmonicsEntry {
        WaveformKey waveform;
        double frequency;
        bool trimHarmonics;
        double harmonicTrimLossShare;
        size_t numberPointsSampledWaveforms;
        Harmonics value;
        size_t bytes;
    };

    struct ProcessedEntry {
        std::vector<double> harmonicsAmplitudes;
        std::vector<double> harmonicsFrequencies;
        WaveformKey waveform;
        bool includeAdvancedData;
        size_t numberPointsSampledWaveforms;
        std::optional<WaveformKey> givenWaveform;
        ProcessedWaveform value;
        size_t bytes;
    };


    // Cooley-Tukey FFT (in-place, breadth-first, decimation-in-frequency)
    // from https://rosettacode.org/wiki/Fast_Fourier_transform#C++
    static void fft(std::vector<std::complex<double>>& x) {
        // DFT
        unsigned int N = x.size(), k = N, n;
        double thetaT = kWaveformPi / N;
        std::complex<double> phiT = std::complex<double>(cos(thetaT), -sin(thetaT)), T;
        while (k > 1) {
            n = k;
            k >>= 1;
            phiT = phiT * phiT;
            T = 1.0L;
            for (unsigned int l = 0; l < k; l++) {
                for (long a = l; a < N; a += n) {
                    long b = a + k;
                    std::complex<double> t = x[a] - x[b];
                    x[a] += x[b];
                    x[b] = t * T;
                }
                T *= phiT;
            }
        }
        // Decimate
        unsigned int m = (unsigned int) log2(N);
        for (unsigned int a = 0; a < N; a++) {
            unsigned int b = a;
            // Reverse bits
            b = (((b & 0xaaaaaaaa) >> 1) | ((b & 0x55555555) << 1));
            b = (((b & 0xcccccccc) >> 2) | ((b & 0x33333333) << 2));
            b = (((b & 0xf0f0f0f0) >> 4) | ((b & 0x0f0f0f0f) << 4));
            b = (((b & 0xff00ff00) >> 8) | ((b & 0x00ff00ff) << 8));
            b = ((b >> 16) | (b << 16)) >> (32 - m);
            if (b > a) {
                std::complex<double> t = x[a];
                x[a] = x[b];
                x[b] = t;
            }
        }
    }

    static double roundFloat(double value, int64_t decimals = 9) {
        return round(value * pow(10, decimals)) / pow(10, decimals);
    }

    // The test on a size alone, for callers here that hold a waveform's data by reference (is_size_power_of_2 takes
    // the vector by value: a copy of every sample to read its size).
    static bool size_is_power_of_2(size_t size) {
        return size > 0 && ((size & (size - 1)) == 0);
    }

    static bool is_size_power_of_2(const std::vector<double>& data) {
        return size_is_power_of_2(data.size());
    }

    static size_t round_up_size_to_power_of_2(size_t size) {
        return pow(2, ceil(log(size) / log(2)));
    }

    static std::vector<double> linear_spaced_array(double a, double b, size_t N) {
        double h = (b - a) / static_cast<double>(N-1);
        std::vector<double> xs(N);
        std::vector<double>::iterator x;
        double val;
        for (x = xs.begin(), val = a; x != xs.end(); ++x, val += h) {
            *x = val;
        }
        return xs;
    }

    static std::vector<size_t> get_main_harmonic_indexes(Harmonics harmonics, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex = std::nullopt) {
        double mainOrMaximumHarmonicAmplitudeTimesRootFrequency = 0;
        if (!mainHarmonicIndex) {
            for (size_t harmonicIndex = 1; harmonicIndex < harmonics.get_amplitudes().size(); ++harmonicIndex) {
                mainOrMaximumHarmonicAmplitudeTimesRootFrequency = std::max(harmonics.get_amplitudes()[harmonicIndex] * sqrt(harmonics.get_frequencies()[harmonicIndex]), mainOrMaximumHarmonicAmplitudeTimesRootFrequency);
            }
        }
        else {
            mainOrMaximumHarmonicAmplitudeTimesRootFrequency = harmonics.get_amplitudes()[mainHarmonicIndex.value()] * sqrt(harmonics.get_frequencies()[mainHarmonicIndex.value()]);
        }

        std::vector<size_t> mainHarmonicIndexes;
        for (size_t harmonicIndex = 1; harmonicIndex < harmonics.get_amplitudes().size(); ++harmonicIndex) {
            if ((harmonics.get_amplitudes()[harmonicIndex] * sqrt(harmonics.get_frequencies()[harmonicIndex])) < mainOrMaximumHarmonicAmplitudeTimesRootFrequency * windingLossesHarmonicAmplitudeThreshold) {
                continue;
            }

            if (std::find(mainHarmonicIndexes.begin(), mainHarmonicIndexes.end(), harmonicIndex) == mainHarmonicIndexes.end()) {
                mainHarmonicIndexes.push_back(harmonicIndex);
            }
        }
        return mainHarmonicIndexes;
    }

    static bool is_close_enough(double x, double y, double error){
        return fabs(x - y) <= error;
    }

    // The vertices create_waveform gives each label that calculate_offset and
    // try_guess_duty_cycle read at FIXED vertex indices: a bipolar rectangle's duty is
    // (time[3] - time[2]) / T, a rectangle's time[2] / T, and so on. Those reads only
    // mean anything on a waveform that has at least that many vertices; one with fewer
    // cannot be the shape its label names. Labels whose values are measured from the
    // samples, not read at fixed indices (sinusoidal, custom, the dead-time variants),
    // are not listed.
    static std::optional<size_t> label_vertex_count(WaveformLabel label) {
        switch (label) {
            case WaveformLabel::TRIANGULAR: return 3;
            case WaveformLabel::UNIPOLAR_TRIANGULAR: return 4;
            case WaveformLabel::RECTANGULAR: return 5;
            case WaveformLabel::UNIPOLAR_RECTANGULAR: return 5;
            case WaveformLabel::BIPOLAR_RECTANGULAR: return 10;
            case WaveformLabel::BIPOLAR_TRIANGULAR: return 6;
            case WaveformLabel::FLYBACK_PRIMARY: return 4;
            case WaveformLabel::FLYBACK_SECONDARY: return 4;
            default: return std::nullopt;
        }
    }

    // Throw when a waveform cannot be the shape its label names, instead of reading the
    // label's vertex indices past the end of its vectors. That read is what returned a
    // processed dutyCycle of -1 (and 6.4e11) for a 3-vertex triangle labelled
    // bipolarRectangular, with offset 0 for a 20 A dc current (ABT #1878). The label got
    // there from a stored "ancillaryLabel": "Triangular", the pre-1.0 spelling: MAS.hpp's
    // generated from_json(WaveformLabel) ignores a string that is not in the enum and
    // leaves its first value, bipolarRectangular.
    static void throw_if_waveform_cannot_be_its_label(const Waveform& waveform, WaveformLabel label) {
        const auto vertexCount = label_vertex_count(label);
        if (!vertexCount) {
            return;
        }
        const size_t numberPoints = waveform.get_data().size();
        const auto time = waveform.get_time();
        if (time && time->size() == numberPoints && numberPoints >= vertexCount.value()) {
            return;
        }
        const std::string labelName = Types::label_name(label);
        std::string reason = !time ? "has no time axis"
                           : time->size() != numberPoints ? "has " + std::to_string(time->size()) + " times for " + std::to_string(numberPoints) + " values"
                           : "has " + std::to_string(numberPoints) + " vertices, and a " + labelName + " has at least " + std::to_string(vertexCount.value());
        throw std::invalid_argument("Waveform labelled " + labelName + " " + reason +
                                    ": its label does not describe its data, so no offset or duty cycle can be read from it. "
                                    "A label spelled the pre-1.0 way (e.g. \"Triangular\") is not a MAS waveformLabel and must be migrated before the waveform is parsed.");
    }

    // The vertices calculate_offset and try_guess_duty_cycle actually index for each label:
    // the highest index read, plus one. A sampled or compressed copy of a labelled waveform is
    // not held to the label's layout (a 0.5-duty bipolar rectangle with no dead time compresses
    // from 10 vertices to 6 and is still a bipolar rectangle), but what is read off it must
    // exist. A triangle's duty is measured from its samples when it has neither 3 nor 4
    // vertices, so it only needs a time axis.
    static std::optional<size_t> label_vertices_read(WaveformLabel label) {
        switch (label) {
            case WaveformLabel::TRIANGULAR: return 1;
            case WaveformLabel::UNIPOLAR_TRIANGULAR: return 2;
            case WaveformLabel::RECTANGULAR: return 3;
            case WaveformLabel::UNIPOLAR_RECTANGULAR: return 3;
            case WaveformLabel::BIPOLAR_RECTANGULAR: return 4;
            case WaveformLabel::BIPOLAR_TRIANGULAR: return 3;
            case WaveformLabel::FLYBACK_PRIMARY: return 2;
            case WaveformLabel::FLYBACK_SECONDARY: return 4;
            default: return std::nullopt;
        }
    }

    // Throw rather than read a label's vertex past the end of a waveform's vectors (ABT #1878).
    static void throw_if_label_reads_past_the_end(const Waveform& waveform, WaveformLabel label) {
        const auto verticesRead = label_vertices_read(label);
        if (!verticesRead) {
            return;
        }
        const size_t numberPoints = waveform.get_data().size();
        const auto time = waveform.get_time();
        if (time && time->size() == numberPoints && numberPoints >= verticesRead.value()) {
            return;
        }
        const std::string labelName = Types::label_name(label);
        std::string reason = !time ? "has no time axis"
                           : time->size() != numberPoints ? "has " + std::to_string(time->size()) + " times for " + std::to_string(numberPoints) + " values"
                           : "has " + std::to_string(numberPoints) + " vertices, and the offset and duty cycle of a " + labelName + " are read from vertex " + std::to_string(verticesRead.value() - 1);
        throw std::invalid_argument("Waveform labelled " + labelName + " " + reason +
                                    ": its label does not describe its data, so no offset or duty cycle can be read from it.");
    }

    // The time-weighted mean of a waveform: over its time axis when it has one, else over its
    // uniform samples (a data-only waveform, which the schema allows).
    static double waveform_mean(const Waveform& waveform) {
        if (waveform.get_time()) {
            return Signals<Types>::calculate_waveform_average(waveform);
        }
        return std::accumulate(waveform.get_data().begin(), waveform.get_data().end(), 0.0) / waveform.get_data().size();
    }

    // A processed offset is the waveform's time-weighted MEAN (ABT #2718; Alf, 2026-12-02), the value
    // create_waveform puts the mean of these shapes on. It was the midpoint (max + min) / 2 for
    // triangular, sinusoidal and custom waveforms and 0 for rectangular ones, while create_waveform
    // centres a rectangle's mean on the offset: rebuilding a custom 0.63-duty voltage as a rectangle
    // from its processed data put a 1.7 V DC term on an inductor's voltage, and a rectangle with a DC
    // part lost it. For a triangle and a sine the mean is the midpoint. Readers that want the level
    // the AC part swings about take calculate_swing_centre, not the offset.
    //
    // The unipolar, flyback and dead-time shapes are not changed: there the offset is a parameter of
    // the shape (the floor, the ramp's start, the conduction levels' shift) that create_waveform reads
    // back the same way, not the mean.
    // The labels whose processed offset is the waveform's mean (see calculate_offset).
    static bool offset_is_mean(WaveformLabel label) {
        switch (label) {
            case WaveformLabel::TRIANGULAR:
            case WaveformLabel::RECTANGULAR:
            case WaveformLabel::SECONDARY_RECTANGULAR:
            case WaveformLabel::SINUSOIDAL:
            case WaveformLabel::CUSTOM:
                return true;
            default:
                return false;
        }
    }

    static double calculate_offset(const Waveform& waveform, WaveformLabel label) {
        throw_if_label_reads_past_the_end(waveform, label);
        switch (label) {
            case WaveformLabel::TRIANGULAR:
                return waveform_mean(waveform);
            case WaveformLabel::UNIPOLAR_TRIANGULAR:
                return *min_element(waveform.get_data().begin(), waveform.get_data().end());
            case WaveformLabel::RECTANGULAR:
                return waveform_mean(waveform);
            case WaveformLabel::UNIPOLAR_RECTANGULAR:
                return *min_element(waveform.get_data().begin(), waveform.get_data().end());
            case WaveformLabel::BIPOLAR_RECTANGULAR:
                return 0;
            case WaveformLabel::BIPOLAR_TRIANGULAR:
                return 0;
            case WaveformLabel::SINUSOIDAL:
                return waveform_mean(waveform);
            case WaveformLabel::CUSTOM:
                return waveform_mean(waveform);
            case WaveformLabel::FLYBACK_PRIMARY:
                if (waveform.get_data().size() == 4) {
                    return waveform.get_data()[0];
                }
                else {
                    return waveform.get_data()[1];
                }
            case WaveformLabel::FLYBACK_SECONDARY:
                return waveform.get_data()[3];
        // FIXED: BUG-06 — Handle missing waveform labels
        case WaveformLabel::SECONDARY_RECTANGULAR:
            return waveform_mean(waveform);
        case WaveformLabel::RECTANGULAR_WITH_DEADTIME:
        case WaveformLabel::SECONDARY_RECTANGULAR_WITH_DEADTIME:
            return 0; // The dead time sits at 0, not at the offset: the offset shifts the conduction levels only
        case WaveformLabel::TRIANGULAR_WITH_DEADTIME:
        case WaveformLabel::FLYBACK_SECONDARY_WITH_DEADTIME:
            return (*max_element(waveform.get_data().begin(), waveform.get_data().end()) +
                    *min_element(waveform.get_data().begin(), waveform.get_data().end())) / 2;
        }
        return 0;
    }

    // The fraction of the period a triangle spends rising: trough to peak.
    //
    // This is what a triangle's duty cycle MEANS, and it is not what the mid-level
    // crossing measures. A triangle crosses its mid-level exactly halfway up and
    // halfway down whatever its ramp rates, so measure_duty_cycle_from_samples
    // answers 0.5 for a 0.1-duty triangle and a 0.9-duty one alike. That is correct
    // for a rectangle, whose level IS the thing that changes, and wrong here.
    //
    // Read off the time axis when there is one, so it is right for a compressed
    // waveform whose points are not equally spaced; sample indices otherwise.
    static double triangle_duty_from_samples(const Waveform& waveform) {
        const auto& data = waveform.get_data();
        const size_t numberPoints = data.size();
        size_t peakIndex = std::distance(data.begin(), max_element(data.begin(), data.end()));
        size_t troughIndex = std::distance(data.begin(), min_element(data.begin(), data.end()));

        const auto timeOptional = waveform.get_time();
        if (timeOptional && timeOptional->size() == numberPoints && numberPoints > 1) {
            const auto& time = *timeOptional;
            // Raw uniform samples stop one step short of the period, so their span is
            // T - dt and is extended by the mean step. A COMPRESSED waveform already
            // spans the whole T: it ends on the wrapped copy of its first point.
            // Extending that again stretched the period by n/(n-1): the 5-vertex
            // magnetizing current of a 0.3-duty rectangle read 0.2969 / 1.25 = 0.2375
            // (ABT #1878). Same tell as the reference sine in the label guess.
            const double span = time.back() - time.front();
            const bool spansWholePeriod = data.back() == data.front();
            double period = spansWholePeriod ? span : span * numberPoints / (numberPoints - 1.0);
            if (period > 0) {
                double rise = time[peakIndex] - time[troughIndex];
                if (rise < 0) {
                    rise += period;
                }
                return rise / period;
            }
        }
        double rise = double((peakIndex + numberPoints - troughIndex) % numberPoints);
        return rise / numberPoints;
    }

    // Measure the duty cycle straight from the samples: the fraction of the period the
    // signal spends above its mid-level, (max + min) / 2.
    //
    // Mid-level is offset-immune. The previous heuristic thresholded at 5% OF THE
    // MAXIMUM, which reports duty = 1 for any unipolar or DC-biased signal, and derived
    // the duty from an index into `data` divided by numberPointsSampledWaveforms — a
    // 128-vs-512 mismatch for imported waveforms (ABT #602).
    //
    // Time-weighted whenever a time vector is present, so it is correct for the
    // uniformly-sampled raw waveform AND for a compressed one, whose points are not
    // equally spaced in time.
    static double measure_duty_cycle_from_samples(const Waveform& waveform) {
        const auto& data = waveform.get_data();
        if (data.size() < 2) {
            throw std::invalid_argument("try_guess_duty_cycle: need at least 2 points to measure a duty cycle");
        }

        double maximum = *max_element(data.begin(), data.end());
        double minimum = *min_element(data.begin(), data.end());
        // Compare with >=, not >, so a constant (or identically zero) waveform — which
        // Inputs does construct while completing an excitation — resolves to 1.0 by the
        // definition itself rather than needing a special case: a DC signal sits at or
        // above its own level for the whole period.
        double midLevel = (maximum + minimum) / 2;

        // get_time() returns the optional BY VALUE, so bind the copy to a named local
        // — a reference into `waveform.get_time().value()` dangles the moment the
        // temporary optional dies (-Werror=dangling-reference catches it).
        const auto timeOptional = waveform.get_time();
        if (timeOptional && timeOptional->size() == data.size()) {
            const auto& time = *timeOptional;
            double totalPeriod = time.back() - time.front();
            if (totalPeriod > 0) {
                double timeOn = 0;
                for (size_t i = 0; i < data.size() - 1; ++i) {
                    if ((data[i] + data[i + 1]) / 2 >= midLevel) {
                        timeOn += time[i + 1] - time[i];
                    }
                }
                return timeOn / totalPeriod;
            }
        }

        // No usable time base: fall back to counting samples, which is exact for a
        // uniformly-sampled waveform. Divide by the full count, not size() - 1.
        size_t pointsOn = 0;
        for (size_t i = 0; i < data.size(); ++i) {
            if (data[i] >= midLevel) {
                pointsOn++;
            }
        }
        return static_cast<double>(pointsOn) / static_cast<double>(data.size());
    }

    // Mean deviation from an ideal triangle of this waveform's own duty, over its
    // mean magnitude — the same ratio guess_sinusoidal_or_custom forms against a
    // reference sine, so the two shapes are judged on one scale.
    static double triangle_fit_error(const Waveform& waveform, double duty) {
        const auto& data = waveform.get_data();
        const size_t numberPoints = data.size();
        double maximum = *max_element(data.begin(), data.end());
        double minimum = *min_element(data.begin(), data.end());
        double peakToPeak = maximum - minimum;
        double offset = (maximum + minimum) / 2;
        size_t troughIndex = std::distance(data.begin(), min_element(data.begin(), data.end()));

        const auto timeOptional = waveform.get_time();
        const bool useTime = timeOptional && timeOptional->size() == numberPoints && numberPoints > 1 &&
                             (timeOptional->back() - timeOptional->front()) > 0;
        double period = 0;
        if (useTime) {
            period = (timeOptional->back() - timeOptional->front()) * numberPoints / (numberPoints - 1.0);
        }

        double error = 0;
        double area = 0;
        for (size_t i = 0; i < numberPoints; ++i) {
            // Position in the period measured FROM THE TROUGH, which is where the
            // ideal triangle below starts its rise.
            double position;
            if (useTime) {
                position = ((*timeOptional)[i] - (*timeOptional)[troughIndex]) / period;
            }
            else {
                position = double((i + numberPoints - troughIndex) % numberPoints) / numberPoints;
            }
            position -= floor(position);
            double shape = position < duty ? (position / duty) * 2 - 1
                                           : 1 - ((position - duty) / (1 - duty)) * 2;
            area += fabs(data[i]);
            error += fabs((shape * peakToPeak / 2 + offset) - data[i]);
        }
        error /= numberPoints;
        area /= numberPoints;
        if (area == 0) {
            return DBL_MAX;
        }
        return error / area;
    }

    // Decide between a sine and an unrecognised shape by comparing the samples against
    // a reference sine of the same peak-to-peak, offset and period.
    //
    // This used to live in two copy-pasted copies, both carrying two defects (ABT #602):
    //   * `area` accumulated a SUM while `error` was averaged, so `error /= area`
    //     divided by N a second time. At N = 512 the 5% threshold became an effective
    //     2560% relative error, CUSTOM was unreachable, and every imported waveform —
    //     rectangles and triangles included — was labelled sinusoidal.
    //   * the reference sine took its period from the NOMINAL sample count instead of
    //     this waveform's, so it ran N/numberPointsSampledWaveforms cycles across the
    //     window it was being compared against.
    // Kept as one helper so the two call sites cannot drift apart again.
    static WaveformLabel guess_sinusoidal_or_custom(const Waveform& waveform) {
        const auto& data = waveform.get_data();
        const size_t numberPoints = data.size();
        if (numberPoints == 0) {
            throw std::invalid_argument("try_guess_waveform_label: waveform has no data");
        }

        double maximum = *max_element(data.begin(), data.end());
        double minimum = *min_element(data.begin(), data.end());
        double peakToPeak = maximum - minimum;
        double offset = (maximum + minimum) / 2;

        // Build the reference sine on the waveform's OWN time axis when it has one.
        // try_guess_waveform_label is normally handed a COMPRESSED waveform, whose
        // points are not equally spaced, so an index-derived angle would compare the
        // signal against a sine that is stretched wherever compression thinned the
        // samples. Index-derived angle is only correct for uniform sampling, which is
        // the no-time fallback below.
        const auto timeOptional = waveform.get_time();
        const bool useTime = timeOptional && timeOptional->size() == numberPoints && numberPoints > 1 &&
                             (timeOptional->back() - timeOptional->front()) > 0;

        double period = 0;
        if (useTime) {
            const auto& time = *timeOptional;
            double span = time.back() - time.front();
            // Two bases reach here and they do NOT span the period the same way.
            //
            // Raw uniform samples stop one step short of it, so the span is T - dt and
            // has to be extended by the mean step. A COMPRESSED waveform does not:
            // compress_waveform appends the wrapped copy of the first point at
            // time.back() + dt before it starts, so its span is already a whole T and
            // extending it again stretches the period by n/(n-1) — 3.6% at the 29
            // points a measured triangle compresses to. That skew is what made an
            // earlier attempt at phase estimation rotate the reference sine off every
            // imported waveform.
            //
            // The wrapped copy is the tell, and it is exact: a compressed waveform
            // ends on the very value it starts on.
            const bool spansWholePeriod = data.back() == data.front();
            period = spansWholePeriod ? span : span * numberPoints / (numberPoints - 1.0);
        }

        auto angleAt = [&](size_t i) {
            return useTime ? 2 * kWaveformPi * ((*timeOptional)[i] - timeOptional->front()) / period
                           : i * 2 * kWaveformPi / numberPoints;
        };

        // The projection below is a quadrature, and a compressed waveform is a
        // brutally uneven mesh: consecutive points sit 10 ns apart where the signal
        // curves and 1.5 us apart where it runs straight, so an unweighted sum leans
        // wherever compression left the points dense.
        //
        // Weight each point by half the distance between its neighbours — the
        // trapezoid rule on a periodic mesh. A one-sided (next - this) weight is NOT
        // good enough here: on a mesh whose spacing varies by two orders of magnitude
        // it biases the projection by a consistent 15 degrees, which is exactly how an
        // earlier attempt at this rotated the reference sine off every imported
        // waveform. Where the waveform wraps, the repeated final point is excluded
        // rather than counted twice.
        const size_t distinctPoints = (useTime && data.back() == data.front() && numberPoints > 1)
                                          ? numberPoints - 1
                                          : numberPoints;
        auto weightAt = [&](size_t i) {
            if (!useTime) {
                return 1.0;
            }
            const auto& time = *timeOptional;
            double previous = (i == 0) ? time[distinctPoints - 1] - period : time[i - 1];
            double next = (i + 1 >= distinctPoints) ? time[0] + period : time[i + 1];
            return (next - previous) / 2;
        };

        // Find the fundamental's phase before comparing. One DFT bin gives it: for
        // A·sin(θ + φ) the sin-projection goes as cos φ and the cos-projection as
        // sin φ, so atan2(cosProjection, sinProjection) is φ. Each sample is weighted
        // by its own time step, which is what makes this valid on the unevenly spaced
        // compressed waveform as well as on raw samples — and on a compressed one the
        // trailing wrapped point correctly weighs zero, since it repeats the first.
        //
        // A signal with no fundamental has no phase to find and keeps zero; it is not
        // a sine either way, and the error test below is what says so.
        // The angles, their sines and cosines, and the weights depend on the time axis alone (or, without one, on the
        // number of points): a solve hands this the same axis under scaled data again and again. Exact-input memo of
        // the last axis per thread, bit for bit; the sines of the phase-shifted angles are kept for the last phase too.
        struct ReferenceSine {
            bool useTime = false;
            size_t numberPoints = 0;
            size_t distinctPoints = 0;
            double period = 0;
            std::vector<double> time;
            std::vector<double> angle, sine, cosine, weight;
            bool hasShifted = false;
            double phase = 0;
            std::vector<double> shiftedSine;
        };
        // The last four axes (a solve alternates between a few: the current's, the flux density's, ...), most recent first.
        thread_local std::vector<ReferenceSine> references;
        auto sameBits = [](double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; };
        auto isThisAxis = [&](const ReferenceSine& candidate) {
            return candidate.numberPoints == numberPoints && candidate.useTime == useTime &&
                   candidate.distinctPoints == distinctPoints && sameBits(candidate.period, period) &&
                   (!useTime || (candidate.time.size() == timeOptional->size() &&
                                 std::memcmp(candidate.time.data(), timeOptional->data(), numberPoints * sizeof(double)) == 0));
        };
        auto found = std::find_if(references.begin(), references.end(), isThisAxis);
        const bool sameAxis = found != references.end();
        if (sameAxis) {
            std::rotate(references.begin(), found, found + 1);
        }
        else {
            if (references.size() == 4) {
                references.pop_back();
            }
            references.insert(references.begin(), ReferenceSine{});
        }
        ReferenceSine& reference = references.front();
        if (!sameAxis) {
            reference.useTime = useTime;
            reference.numberPoints = numberPoints;
            reference.distinctPoints = distinctPoints;
            reference.period = period;
            if (useTime) {
                reference.time = *timeOptional;
            }
            reference.angle.resize(numberPoints);
            reference.sine.resize(distinctPoints);
            reference.cosine.resize(distinctPoints);
            reference.weight.resize(distinctPoints);
            for (size_t i = 0; i < numberPoints; ++i) {
                reference.angle[i] = angleAt(i);
            }
            for (size_t i = 0; i < distinctPoints; ++i) {
                reference.weight[i] = weightAt(i);
                reference.sine[i] = sin(reference.angle[i]);
                reference.cosine[i] = cos(reference.angle[i]);
            }
        }

        double sinProjection = 0;
        double cosProjection = 0;
        for (size_t i = 0; i < distinctPoints; ++i) {
            double centered = data[i] - offset;
            sinProjection += reference.weight[i] * centered * reference.sine[i];
            cosProjection += reference.weight[i] * centered * reference.cosine[i];
        }
        double phase = (sinProjection == 0 && cosProjection == 0) ? 0 : atan2(cosProjection, sinProjection);

        if (!reference.hasShifted || !sameBits(reference.phase, phase)) {
            reference.shiftedSine.resize(numberPoints);
            for (size_t i = 0; i < numberPoints; ++i) {
                reference.shiftedSine[i] = sin(reference.angle[i] + phase);
            }
            reference.phase = phase;
            reference.hasShifted = true;
        }

        double error = 0;
        double area = 0;
        for (size_t i = 0; i < numberPoints; ++i) {
            double calculatedData = (reference.shiftedSine[i] * peakToPeak / 2) + offset;
            area += fabs(data[i]);
            error += fabs(calculatedData - data[i]);
        }
        error /= numberPoints;  // mean absolute deviation
        area /= numberPoints;   // mean magnitude — both sides of the ratio are now means

        if (area == 0) {
            // Identically zero: there is no shape to recognise. Not a sine.
            return WaveformLabel::CUSTOM;
        }
        error /= area;

        // Measured data never survives the vertex tests above — a real triangle
        // carries enough noise that compression leaves it 27 to 32 points, never the
        // 3 those tests demand — so before this fell through to CUSTOM, SINUSOIDAL
        // and CUSTOM were the only two labels an imported waveform could ever get.
        // A quarter of the CoreDataX exchange is triangular and was reaching CUSTOM
        // that way, taking its duty with it.
        //
        // The sine above is recognised by a TOLERANCE, not by exactness, which is why
        // it survives noise. Hold a triangle to the same standard, on the same scale:
        // fit one of the waveform's own measured duty and take whichever reference
        // sits closer, provided it is inside the tolerance. On 200 real MagNet
        // triangles this scores a median 2.5% and puts 195 of them under 5%.
        double triangleDuty = triangle_duty_from_samples(waveform);
        double triangleError = DBL_MAX;
        if (triangleDuty > 0 && triangleDuty < 1) {
            triangleError = triangle_fit_error(waveform, triangleDuty);
        }

        if (triangleError < error) {
            return triangleError < 0.05 ? WaveformLabel::TRIANGULAR : WaveformLabel::CUSTOM;
        }
        if (error < 0.05) {
            return WaveformLabel::SINUSOIDAL;
        }
        return WaveformLabel::CUSTOM;
    }

    // try_guess_waveform_label once the vertex-test copy is known: compressedWaveform is
    // compress_waveform(waveform) when the waveform is sampled, the waveform itself otherwise. Split out so
    // calculate_basic_processed_data, which compresses the same waveform for its own reads, does not compress it twice.
    static WaveformLabel guess_waveform_label(const Waveform& waveform, const Waveform& compressedWaveform, size_t numberPointsSampledWaveforms) {
        if (waveform.get_ancillary_label()) {
            return waveform.get_ancillary_label().value();
        }

        double period = 0;
        if (compressedWaveform.get_time()) {
            period = compressedWaveform.get_time()->back() - compressedWaveform.get_time()->front();
        }

        // Volt-second balance of a 5-point rectangle (RECTANGULAR vs UNIPOLAR_RECTANGULAR).
        // The vertex tests accept an edge anywhere within edgeTimeTolerance of where it
        // should be, so a balanced rectangle can carry a volt-second error of up to its
        // peak-to-peak times that time: it is the tolerance for the balance, in V*s. (The
        // test used to take `period` itself, in seconds, as the tolerance: a sampled
        // -250/+750 V rectangle, whose high plateau the sampler shortens by one sample, was
        // 7.8e-5 V*s "out" of balance against 1e-5 and labelled unipolar, while a genuinely
        // unipolar 0/1 V one at 100 kHz, 2.5e-6 V*s, passed as balanced.)
        const double edgeTimeTolerance = 1.5 * period / numberPointsSampledWaveforms;
        double voltSecondTolerance = 0;
        // UNIPOLAR means one polarity: a rectangle whose levels lie on both sides of zero is
        // bipolar whatever its volt-second balance, so it is RECTANGULAR (with an offset when
        // unbalanced, e.g. +-1 V at duty 0.2), never UNIPOLAR_RECTANGULAR. The balance alone
        // cannot tell them apart: the unipolar 0/1 V rectangle at duty 0.25 is 0.25 p2p*T
        // out of balance, a +-1 V one at duty 0.2 0.3 p2p*T. A level within the same fraction
        // of the peak-to-peak as the edge-time tolerance of the period counts as zero.
        bool levelsOnBothSidesOfZero = false;
        if (!compressedWaveform.get_data().empty()) {
            auto [minimumIt, maximumIt] = std::minmax_element(compressedWaveform.get_data().begin(), compressedWaveform.get_data().end());
            voltSecondTolerance = (*maximumIt - *minimumIt) * edgeTimeTolerance;
            const double levelTolerance = (*maximumIt - *minimumIt) * 1.5 / numberPointsSampledWaveforms;
            levelsOnBothSidesOfZero = *minimumIt < -levelTolerance && *maximumIt > levelTolerance;
        }
        // Each level held from one edge to the next, every interval of the period counted.
        auto rectangleVoltSecondsEdgesAtSecondAndFourthPoints = [&compressedWaveform]() {
            const auto time = compressedWaveform.get_time().value();
            const auto& data = compressedWaveform.get_data();
            return (time[2] - time[0]) * data[2] + (time[4] - time[2]) * data[4];
        };
        auto rectangleVoltSecondsEdgesAtFirstAndThirdPoints = [&compressedWaveform]() {
            const auto time = compressedWaveform.get_time().value();
            const auto& data = compressedWaveform.get_data();
            return (time[1] - time[0]) * data[1] + (time[3] - time[1]) * data[3] + (time[4] - time[3]) * data[4];
        };

        if (compressedWaveform.get_data().size() == 3 &&
            compressedWaveform.get_data()[0] == compressedWaveform.get_data()[2]) {
                return WaveformLabel::TRIANGULAR;
        }
        else if (compressedWaveform.get_time()) {
            if (compressedWaveform.get_data().size() == 4 &&
                is_close_enough(compressedWaveform.get_time().value()[1], compressedWaveform.get_time().value()[2], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[2] == compressedWaveform.get_data()[3] &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[3]) {
                    return WaveformLabel::UNIPOLAR_TRIANGULAR;
            }
            else if (compressedWaveform.get_data().size() == 4 &&
                is_close_enough(compressedWaveform.get_time().value()[1], compressedWaveform.get_time().value()[2], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[3] &&
                (compressedWaveform.get_data()[1] - compressedWaveform.get_data()[0]) *
                (compressedWaveform.get_data()[2] - compressedWaveform.get_data()[0]) > 0) {
                    // A triangle whose apex falls BETWEEN two samples: compression
                    // cannot pick one vertex, so it emits both, and the 3-point test
                    // above misses a waveform that is a perfect triangle. The apex only
                    // lands on a sample when the duty divides the sample count, which
                    // is why an ideal 1024-point triangle was recognised at duty 0.5
                    // and called CUSTOM at 0.1, 0.2, 0.3, 0.7 and 0.8. The two extra
                    // points are adjacent samples on the same side of the trough;
                    // try_guess_duty_cycle already averages their times.
                    return WaveformLabel::TRIANGULAR;
            }
            else if (compressedWaveform.get_data().size() == 5 &&
                !levelsOnBothSidesOfZero &&
                !is_close_enough(rectangleVoltSecondsEdgesAtSecondAndFourthPoints(), 0, voltSecondTolerance) &&
                is_close_enough(compressedWaveform.get_time().value()[0], compressedWaveform.get_time().value()[1], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[1] == compressedWaveform.get_data()[2] &&
                is_close_enough(compressedWaveform.get_time().value()[2], compressedWaveform.get_time().value()[3], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[3] == compressedWaveform.get_data()[4] &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[4]) {
                    return WaveformLabel::UNIPOLAR_RECTANGULAR;
            }
            else if (compressedWaveform.get_data().size() == 5 &&
                (levelsOnBothSidesOfZero || is_close_enough(rectangleVoltSecondsEdgesAtSecondAndFourthPoints(), 0, voltSecondTolerance)) &&
                is_close_enough(compressedWaveform.get_time().value()[0], compressedWaveform.get_time().value()[1], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[1] == compressedWaveform.get_data()[2] &&
                is_close_enough(compressedWaveform.get_time().value()[2], compressedWaveform.get_time().value()[3], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[3] == compressedWaveform.get_data()[4] &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[4]) {
                    return WaveformLabel::RECTANGULAR;
            }
            else if (compressedWaveform.get_data().size() == 5 &&
                (levelsOnBothSidesOfZero || is_close_enough(rectangleVoltSecondsEdgesAtFirstAndThirdPoints(), 0, voltSecondTolerance)) &&
                is_close_enough(compressedWaveform.get_time().value()[1], compressedWaveform.get_time().value()[2], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[1] &&
                is_close_enough(compressedWaveform.get_time().value()[3], compressedWaveform.get_time().value()[4], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[2] == compressedWaveform.get_data()[3] &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[4]) {
                    return WaveformLabel::RECTANGULAR;
            }
            else if (compressedWaveform.get_data().size() == 10 &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[1] &&
                is_close_enough(compressedWaveform.get_time().value()[1], compressedWaveform.get_time().value()[2], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[2] == compressedWaveform.get_data()[3] &&
                is_close_enough(compressedWaveform.get_time().value()[3], compressedWaveform.get_time().value()[4], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[4] == compressedWaveform.get_data()[5] &&
                is_close_enough(compressedWaveform.get_time().value()[5], compressedWaveform.get_time().value()[6], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[6] == compressedWaveform.get_data()[7] &&
                is_close_enough(compressedWaveform.get_time().value()[7], compressedWaveform.get_time().value()[8], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[8] == compressedWaveform.get_data()[9] &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[9]) {
                    return WaveformLabel::BIPOLAR_RECTANGULAR;
            }
            else if (compressedWaveform.get_data().size() == 6 &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[1] &&
                is_close_enough(compressedWaveform.get_time().value()[2] - compressedWaveform.get_time().value()[1], compressedWaveform.get_time().value()[4] - compressedWaveform.get_time().value()[3], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[2] == compressedWaveform.get_data()[3] &&
                compressedWaveform.get_data()[4] == compressedWaveform.get_data()[5] &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[5]) {
                    return WaveformLabel::BIPOLAR_TRIANGULAR;
            }
            else if (compressedWaveform.get_data().size() == 5 &&
                is_close_enough(compressedWaveform.get_time().value()[0], compressedWaveform.get_time().value()[1], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[1] < compressedWaveform.get_data()[2] &&
                is_close_enough(compressedWaveform.get_time().value()[2], compressedWaveform.get_time().value()[3], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[3] == compressedWaveform.get_data()[4] &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[4]) {
                    return WaveformLabel::FLYBACK_PRIMARY;
            }
            else if (compressedWaveform.get_data().size() == 5 &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[1] &&
                is_close_enough(compressedWaveform.get_time().value()[1], compressedWaveform.get_time().value()[2], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[2] > compressedWaveform.get_data()[3] &&
                is_close_enough(compressedWaveform.get_time().value()[3], compressedWaveform.get_time().value()[4], 1.5 * period / numberPointsSampledWaveforms) &&
                compressedWaveform.get_data()[0] == compressedWaveform.get_data()[4]) {
                    return WaveformLabel::FLYBACK_SECONDARY;
            }
            else {
                return guess_sinusoidal_or_custom(waveform);
            }
        }
        else {
            return guess_sinusoidal_or_custom(waveform);
        }
    }

    // True when the time axis steps uniformly (to 1e-6 of the mean step): the only waveforms that
    // can be read as uniform samples. N points on an uneven axis are knots, whatever their count.
    static bool has_uniform_time_step(const std::vector<double>& time) {
        if (time.size() < 2) {
            return false;
        }
        const double step = (time.back() - time.front()) / static_cast<double>(time.size() - 1);
        if (!(step > 0)) {
            return false;
        }
        for (size_t i = 1; i < time.size(); ++i) {
            if (std::fabs((time[i] - time[i - 1]) - step) > 1e-6 * step) {
                return false;
            }
        }
        return true;
    }

    // Exact Fourier coefficients c_0..c_{N/2} of the periodic linear interpolant of N uniform
    // samples: linear interpolation is the samples convolved with a one-sample triangle, whose
    // spectrum is sinc^2, so c_k = DFT_N[k] / N * sinc^2(pi k / N) (ABT #1460).
    static std::vector<std::complex<double>> uniform_samples_exact_coefficients(const Waveform& sampledWaveform) {
        const auto& values = sampledWaveform.get_data();
        const size_t numberSamples = values.size();
        if (numberSamples < 2 || (numberSamples & (numberSamples - 1)) != 0) {
            Types::fail(ErrorCode::INVALID_INPUT, "Sampled waveform size is not a power of 2: " + std::to_string(numberSamples));
        }
        if (sampledWaveform.get_time()) {
            // The sinc^2 factor holds for uniform samples only; unevenly spaced "samples" could be
            // knots or samples, and the two give different harmonics.
            const std::vector<double> time = sampledWaveform.get_time().value();  // get_time() returns by value
            if (time.size() != numberSamples) {
                Types::fail(ErrorCode::INVALID_INPUT, "Sampled waveform has " + std::to_string(time.size()) + " time values for " + std::to_string(numberSamples) + " samples");
            }
            const double step = (time.back() - time.front()) / static_cast<double>(numberSamples - 1);
            if (!(step > 0)) {
                Types::fail(ErrorCode::INVALID_INPUT, "Sampled waveform spans no time");
            }
            for (size_t i = 1; i < numberSamples; ++i) {
                if (std::fabs((time[i] - time[i - 1]) - step) > 1e-6 * step) {
                    char detail[160];
                    std::snprintf(detail, sizeof(detail), " (%.6e s vs %.6e s; t0 = %.6e s, t_end = %.6e s)", time[i] - time[i - 1], step, time.front(), time.back());
                    Types::fail(ErrorCode::INVALID_INPUT, "A waveform of " + std::to_string(numberSamples) +
                        " points is read as uniform samples, but its time step varies at point " + std::to_string(i) +
                        detail + ": samples or knots is ambiguous");
                }
            }
        }
        std::vector<std::complex<double>> spectrum(values.begin(), values.end());
        fft(spectrum);
        const size_t numberHarmonics = numberSamples / 2;
        std::vector<std::complex<double>> coefficients(numberHarmonics + 1);
        const double numberSamplesDouble = static_cast<double>(numberSamples);
        coefficients[0] = spectrum[0] / numberSamplesDouble;
        for (size_t k = 1; k <= numberHarmonics; ++k) {
            double x = kWaveformPi * static_cast<double>(k) / numberSamplesDouble;
            double sinc = std::sin(x) / x;
            coefficients[k] = spectrum[k] / numberSamplesDouble * (sinc * sinc);
        }
        return coefficients;
    }

    // The DFT of x (size a power of 2), in place: decimation in frequency like fft, but each stage walks its blocks with
    // unit stride and reads its twiddles from a table e^{-2 pi j m / N} built once per size and thread (fft walks every
    // block once per twiddle, N / len apart, which for N in the thousands misses the cache on every butterfly). For the
    // moment spectra of dense_knots_exact_coefficients only: it rounds differently from fft, so the paths that have
    // always used fft keep it.
    static void fft_unit_stride(std::vector<std::complex<double>>& x) {
        const size_t N = x.size();
        if (N < 2) {
            return;
        }
        // Per stage of half-length h (N/2, N/4, ..., 1) its h twiddles e^{-2 pi j m / (2 h)}, stored one stage after the
        // other so every stage reads them in order; and the bit-reversal permutation as swap pairs.
        thread_local std::vector<double> twiddles;
        thread_local std::vector<std::pair<uint32_t, uint32_t>> swaps;
        thread_local size_t tablesSize = 0;
        if (tablesSize != N) {
            twiddles.clear();
            for (size_t half = N / 2; half >= 1; half /= 2) {
                for (size_t m = 0; m < half; ++m) {
                    const double angle = -kWaveformPi * static_cast<double>(m) / static_cast<double>(half);
                    twiddles.push_back(std::cos(angle));
                    twiddles.push_back(std::sin(angle));
                }
            }
            unsigned int bits = 0;
            while ((size_t(1) << bits) < N) {
                ++bits;
            }
            swaps.clear();
            for (size_t a = 0; a < N; ++a) {
                size_t b = 0;
                for (unsigned int bit = 0; bit < bits; ++bit) {
                    b |= ((a >> bit) & 1u) << (bits - 1 - bit);
                }
                if (b > a) {
                    swaps.emplace_back(static_cast<uint32_t>(a), static_cast<uint32_t>(b));
                }
            }
            tablesSize = N;
        }
        double* values = reinterpret_cast<double*>(x.data());
        const double* table = twiddles.data();
        for (size_t half = N / 2; half >= 1; half /= 2) {
            const size_t length = 2 * half;
            for (size_t start = 0; start < N; start += length) {
                double* top = values + 2 * start;
                double* bottom = values + 2 * (start + half);
                for (size_t j = 0; j < half; ++j) {
                    const double ur = top[2 * j], ui = top[2 * j + 1];
                    const double vr = bottom[2 * j], vi = bottom[2 * j + 1];
                    const double wr = table[2 * j], wi = table[2 * j + 1];
                    const double dr = ur - vr, di = ui - vi;
                    top[2 * j] = ur + vr;
                    top[2 * j + 1] = ui + vi;
                    bottom[2 * j] = dr * wr - di * wi;
                    bottom[2 * j + 1] = dr * wi + di * wr;
                }
            }
            table += 2 * half;
        }
        for (const auto& [a, b] : swaps) {
            std::swap(x[a], x[b]);
        }
    }

    // Gauss-Legendre nodes and weights on [0, 1], exact for polynomials up to degree 2 n - 1.
    // Newton on P_n from the Chebyshev guesses; computed once per n.
    static void gauss_legendre_unit_interval(size_t n, std::vector<double>& nodes, std::vector<double>& weights) {
        nodes.assign(n, 0);
        weights.assign(n, 0);
        auto legendre = [n](double at, double& value, double& slope) {
            double p0 = 1, p1 = at;
            for (size_t order = 2; order <= n; ++order) {
                double p2 = ((2.0 * static_cast<double>(order) - 1) * at * p1 - (static_cast<double>(order) - 1.0) * p0) / static_cast<double>(order);
                p0 = p1;
                p1 = p2;
            }
            value = p1;
            slope = static_cast<double>(n) * (at * p1 - p0) / (at * at - 1);
        };
        for (size_t i = 0; i < n; ++i) {
            double x = std::cos(kWaveformPi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
            double value = 0, derivative = 0;
            bool converged = false;
            for (int iteration = 0; iteration < 100 && !converged; ++iteration) {
                legendre(x, value, derivative);
                double step = value / derivative;
                x -= step;
                converged = std::fabs(step) < 1e-15;
            }
            if (!converged) {
                Types::fail(ErrorCode::CALCULATION_DIVERGED, "Gauss-Legendre node " + std::to_string(i) + " of " + std::to_string(n) + " did not converge");
            }
            legendre(x, value, derivative);
            nodes[i] = 0.5 * (1 - x);
            weights[i] = 1.0 / ((1 - x * x) * derivative * derivative);  // 2 / ((1 - x^2) P_n'^2) on [-1, 1], halved for [0, 1]
        }
    }

    // Exact Fourier coefficients c_0..c_{M/2} of the PERIODIC piecewise-linear waveform through the
    // knots (time, data) on a CLOSED axis (last knot at t0 + T), M a power of 2, in O(P M log M + P
    // knots) rather than the closed form's O(knots x M) (ABT #2575). The waveform is split as
    // x = x_s + e:
    //  - x_s is the linear interpolant of x at the M instants t_m = t0 + m T / M, whose series is
    //    exact by uniform_samples_exact_coefficients (DFT_M times sinc^2);
    //  - e = x - x_s is piecewise linear and lives only in the cells [t_m, t_m+1] that hold a knot
    //    (it is 0 at every instant where x_s samples x). With u = (t - tc_m) / h in [-1/2, 1/2] around
    //    the cell centre tc_m = t0 + (m + 1/2) h, h = T / M, and theta_k = 2 pi k / M,
    //      c_k(e) = 1/T e^{-j theta_k / 2} sum_p (-j theta_k)^p / p! DFT_M[mu_p](k),
    //      mu_p[m] = int_cell e(t) u^p dt,
    //    and |theta_k u| <= pi / 2 for k <= M / 2, so the series is cut after p = 21, where its
    //    remainder is below 3e-16 of int |e|.
    // Resampling x at M points and keeping only x_s (what this replaces) misplaced every corner that
    // fell between two instants: an 18 kHz triangle given by its 601 corners per 60 Hz line period
    // read 25 % low in 1024 samples, and its 900th harmonic aliased to the 124th.
    static std::vector<std::complex<double>> dense_knots_exact_coefficients(const std::vector<double>& time, const std::vector<double>& data, size_t numberSamples) {
        if (numberSamples < 2 || (numberSamples & (numberSamples - 1)) != 0) {
            Types::fail(ErrorCode::INVALID_INPUT, "Dense-knot Fourier coefficients: the grid size is not a power of 2: " + std::to_string(numberSamples));
        }
        if (time.size() != data.size() || data.size() < 2) {
            Types::fail(ErrorCode::INVALID_INPUT, "Dense-knot Fourier coefficients: the waveform has " + std::to_string(time.size()) +
                                        " time values for " + std::to_string(data.size()) + " data values (at least 2 needed)");
        }
        for (size_t i = 0; i < data.size(); ++i) {
            if (!std::isfinite(time[i]) || !std::isfinite(data[i])) {
                Types::fail(ErrorCode::INVALID_INPUT, "Dense-knot Fourier coefficients: knot " + std::to_string(i) + " is not finite");
            }
            if (i > 0 && time[i] < time[i - 1]) {
                Types::fail(ErrorCode::INVALID_INPUT, "Dense-knot Fourier coefficients: time runs backwards at knot " + std::to_string(i));
            }
        }
        const double t0 = time.front();
        const double period = time.back() - t0;
        if (!(period > 0)) {
            Types::fail(ErrorCode::INVALID_INPUT, "Dense-knot Fourier coefficients: the knots span no time, period = " + std::to_string(period));
        }
        const size_t M = numberSamples;
        const double numberSamplesDouble = static_cast<double>(M);
        std::vector<double> grid(M + 1);
        for (size_t m = 0; m < M; ++m) {
            grid[m] = t0 + period * (static_cast<double>(m) / numberSamplesDouble);
        }
        grid[M] = time.back();

        // x at the grid instants, each read on the first segment of positive length that reaches it.
        std::vector<double> gridValues(M + 1);
        {
            size_t segment = 0;
            for (size_t m = 0; m < M; ++m) {
                while (segment + 1 < data.size() && (time[segment + 1] < grid[m] || time[segment + 1] == time[segment])) {
                    ++segment;
                }
                if (segment + 1 >= data.size()) {
                    Types::fail(ErrorCode::INVALID_INPUT, "Dense-knot Fourier coefficients: grid instant " + std::to_string(m) + " lies on no segment of the waveform");
                }
                gridValues[m] = kWaveformLerp(data[segment], data[segment + 1], (grid[m] - time[segment]) / (time[segment + 1] - time[segment]));
            }
            gridValues[M] = gridValues[0];  // periodic
        }

        Waveform samples;
        samples.set_data(std::vector<double>(gridValues.begin(), gridValues.begin() + static_cast<std::ptrdiff_t>(M)));
        std::vector<std::complex<double>> coefficients = uniform_samples_exact_coefficients(samples);

        // static: MSVC does not accept a captured local constexpr as a constant inside the lambdas below (C2131).
        static constexpr size_t numberMoments = 22;  // p = 0..21
        static const std::pair<std::vector<double>, std::vector<double>> quadrature = [] {
            std::pair<std::vector<double>, std::vector<double>> nodesAndWeights;
            gauss_legendre_unit_interval(12, nodesAndWeights.first, nodesAndWeights.second);  // exact to degree 23 >= 1 + 21 (numberNodes)
            return nodesAndWeights;
        }();
        const auto& nodes = quadrature.first;
        const auto& weights = quadrature.second;
        static constexpr size_t numberNodes = 12;

        // mu_p[m], stored p-major. The pieces are the segments of x cut at the grid instants.
        std::vector<double> moments(numberMoments * M, 0.0);
        bool anyCorrection = false;
        // The pieces of a cell come one after another (the cell index only grows), so a cell's moments are summed in
        // registers, in the same order as into the array, and stored once when the next cell starts. Summed in the
        // p-major array itself, the 22 moments of a cell sit M doubles apart: every node's 22 updates fell in one cache
        // set and missed.
        double cellMoments[numberMoments] = {};
        size_t momentsCell = 0;
        bool momentsCellOpen = false;
        auto store_cell_moments = [&]() {
            if (momentsCellOpen) {
                for (size_t p = 0; p < numberMoments; ++p) {
                    moments[p * M + momentsCell] = cellMoments[p];
                }
            }
        };
        // Every piece (a segment of x cut at the grid instants) with x - x_s at its two ends, in time order.
        auto walk_pieces = [&](auto&& visit) {
            size_t cell = 0;
            for (size_t segment = 0; segment + 1 < data.size(); ++segment) {
                const double segmentStart = time[segment];
                const double segmentEnd = time[segment + 1];
                const double segmentLength = segmentEnd - segmentStart;
                if (segmentLength == 0) {
                    continue;  // a step: no area
                }
                double a = segmentStart;
                while (a < segmentEnd) {
                    while (cell + 1 < M && grid[cell + 1] <= a) {
                        ++cell;
                    }
                    const double b = std::min(segmentEnd, grid[cell + 1]);
                    if (!(b > a)) {
                        Types::fail(ErrorCode::INVALID_INPUT, "Dense-knot Fourier coefficients: segment " + std::to_string(segment) +
                                                    " does not advance through cell " + std::to_string(cell));
                    }
                    const double cellStart = grid[cell];
                    const double cellLength = grid[cell + 1] - cellStart;
                    auto residual = [&](double t) {
                        const double x = kWaveformLerp(data[segment], data[segment + 1], (t - segmentStart) / segmentLength);
                        const double xs = kWaveformLerp(gridValues[cell], gridValues[cell + 1], (t - cellStart) / cellLength);
                        return x - xs;
                    };
                    visit(cell, cellStart, cellLength, a, b, residual(a), residual(b));
                    a = b;
                }
            }
        };

        // |c_k(e)| <= 1/T int |e| dt for every k, and int |e| <= sum of (b - a) (|e_a| + |e_b|) / 2 over the pieces (e is
        // linear on each). When that bound is within the rounding of the series itself (64 ulp of the largest |x|, the
        // DFT's own error is about log2 M ulp of it), the knots lie on the grid up to rounding (x_s already IS x: uniform
        // samples given as dense knots) and the correction is not computed.
        double largestMagnitude = 0;
        for (double value : data) {
            largestMagnitude = std::max(largestMagnitude, std::fabs(value));
        }
        double residualBound = 0;
        walk_pieces([&](size_t, double, double, double a, double b, double ea, double eb) {
            residualBound += (b - a) * (std::fabs(ea) + std::fabs(eb)) / 2;
        });
        if (residualBound / period <= 64 * std::numeric_limits<double>::epsilon() * largestMagnitude) {
            return coefficients;
        }

        walk_pieces([&](size_t cell, double cellStart, double cellLength, double a, double b, double ea, double eb) {
            if (ea != 0 || eb != 0) {
                anyCorrection = true;
                if (!momentsCellOpen || momentsCell != cell) {
                    store_cell_moments();
                    std::fill(std::begin(cellMoments), std::end(cellMoments), 0.0);
                    momentsCell = cell;
                    momentsCellOpen = true;
                }
                const double centre = cellStart + 0.5 * cellLength;
                const double pieceLength = b - a;
                // The nodes side by side: each moment is the sum over the nodes of weight x e x u^p, the powers of u
                // advanced for all nodes at once (independent lanes rather than one chain of 22 products per node).
                double nodeTerm[numberNodes];
                double nodeU[numberNodes];
                for (size_t g = 0; g < numberNodes; ++g) {
                    const double s = nodes[g];
                    nodeU[g] = (a + s * pieceLength - centre) / cellLength;
                    nodeTerm[g] = weights[g] * pieceLength * kWaveformLerp(ea, eb, s);
                }
                static_assert(numberNodes == 12, "the pairwise sum below adds 12 nodes");
                for (size_t p = 0; p < numberMoments; ++p) {
                    // A fixed pairwise sum (depth 4, not a chain of 12 additions).
                    const double sum = ((nodeTerm[0] + nodeTerm[1]) + (nodeTerm[2] + nodeTerm[3])) +
                                       ((nodeTerm[4] + nodeTerm[5]) + (nodeTerm[6] + nodeTerm[7])) +
                                       ((nodeTerm[8] + nodeTerm[9]) + (nodeTerm[10] + nodeTerm[11]));
                    for (size_t g = 0; g < numberNodes; ++g) {
                        nodeTerm[g] *= nodeU[g];
                    }
                    cellMoments[p] += sum;
                }
            }
        });
        store_cell_moments();
        if (!anyCorrection) {
            return coefficients;
        }

        // DFT of the real moment arrays two at a time: z = mu_p + j mu_{p+1}.
        const size_t numberHarmonics = M / 2;
        std::vector<std::vector<std::complex<double>>> momentSpectra(numberMoments, std::vector<std::complex<double>>(numberHarmonics + 1));
        std::vector<std::complex<double>> packed(M);
        for (size_t p = 0; p < numberMoments; p += 2) {
            for (size_t m = 0; m < M; ++m) {
                packed[m] = std::complex<double>(moments[p * M + m], moments[(p + 1) * M + m]);
            }
            fft_unit_stride(packed);
            for (size_t k = 0; k <= numberHarmonics; ++k) {
                const std::complex<double> zk = packed[k];
                const std::complex<double> zmk = std::conj(packed[(M - k) % M]);
                momentSpectra[p][k] = 0.5 * (zk + zmk);
                momentSpectra[p + 1][k] = std::complex<double>(0, -0.5) * (zk - zmk);
            }
        }
        for (size_t k = 0; k <= numberHarmonics; ++k) {
            const double theta = 2 * kWaveformPi * static_cast<double>(k) / numberSamplesDouble;
            // factor = (-j theta)^p / p!, advanced by real arithmetic: (fr + j fi) (-j theta / (p + 1)).
            double factorRe = 1.0;
            double factorIm = 0.0;
            double sumRe = 0;
            double sumIm = 0;
            for (size_t p = 0; p < numberMoments; ++p) {
                const std::complex<double> spectrum = momentSpectra[p][k];
                sumRe += factorRe * spectrum.real() - factorIm * spectrum.imag();
                sumIm += factorRe * spectrum.imag() + factorIm * spectrum.real();
                const double scale = theta / static_cast<double>(p + 1);
                const double nextRe = factorIm * scale;
                factorIm = -factorRe * scale;
                factorRe = nextRe;
            }
            const std::complex<double> sum(sumRe, sumIm);
            coefficients[k] += std::polar(1.0, -0.5 * theta) * sum / period;
        }
        return coefficients;
    }

    // The enumerator's own name, for messages.
    static std::string label_enumerator(WaveformLabel label) {
        switch (label) {
            case WaveformLabel::BIPOLAR_RECTANGULAR: return "BIPOLAR_RECTANGULAR";
            case WaveformLabel::BIPOLAR_TRIANGULAR: return "BIPOLAR_TRIANGULAR";
            case WaveformLabel::CUSTOM: return "CUSTOM";
            case WaveformLabel::FLYBACK_PRIMARY: return "FLYBACK_PRIMARY";
            case WaveformLabel::FLYBACK_SECONDARY: return "FLYBACK_SECONDARY";
            case WaveformLabel::FLYBACK_SECONDARY_WITH_DEADTIME: return "FLYBACK_SECONDARY_WITH_DEADTIME";
            case WaveformLabel::RECTANGULAR: return "RECTANGULAR";
            case WaveformLabel::RECTANGULAR_DCM: return "RECTANGULAR_DCM";
            case WaveformLabel::RECTANGULAR_WITH_DEADTIME: return "RECTANGULAR_WITH_DEADTIME";
            case WaveformLabel::SECONDARY_RECTANGULAR: return "SECONDARY_RECTANGULAR";
            case WaveformLabel::SECONDARY_RECTANGULAR_WITH_DEADTIME: return "SECONDARY_RECTANGULAR_WITH_DEADTIME";
            case WaveformLabel::SINUSOIDAL: return "SINUSOIDAL";
            case WaveformLabel::TRIANGULAR: return "TRIANGULAR";
            case WaveformLabel::TRIANGULAR_WITH_DEADTIME: return "TRIANGULAR_WITH_DEADTIME";
            case WaveformLabel::UNIPOLAR_RECTANGULAR: return "UNIPOLAR_RECTANGULAR";
            case WaveformLabel::UNIPOLAR_TRIANGULAR: return "UNIPOLAR_TRIANGULAR";
        }
        Types::fail(ErrorCode::INVALID_INPUT, "Unknown waveform label " + std::to_string(static_cast<int>(label)));
    }

    // The three steps every signal operation ends with, at the caller's sampling options.
    static Waveform sample(const SamplingOptions& options, const Waveform& waveform, double frequency,
                           std::optional<size_t> numberPoints = std::nullopt) {
        return Signals<Types>::calculate_sampled_waveform(waveform, frequency, numberPoints, options.numberPointsSampledWaveforms);
    }
    static Harmonics harmonics_of(const SamplingOptions& options, const Waveform& waveform, double frequency) {
        return Signals<Types>::calculate_harmonics_data(waveform, frequency, options.trimHarmonics, options.harmonicTrimLossShare,
                                                        options.numberPointsSampledWaveforms);
    }
    // Harmonics of `waveform` from its own knots when it has a time axis, else of `sampledWaveform`.
    static Harmonics harmonics_of(const SamplingOptions& options, const Waveform& waveform, const Waveform& sampledWaveform, double frequency) {
        return harmonics_of(options, Types::time_ref(waveform) ? waveform : sampledWaveform, frequency);
    }
    static ProcessedWaveform processed_of(const SamplingOptions& options, const SignalDescriptor& signal, const Waveform& sampledWaveform,
                                          bool includeAdvancedData, std::optional<ProcessedWaveform> processed = std::nullopt) {
        return Signals<Types>::calculate_processed_data(signal, sampledWaveform, includeAdvancedData, processed, options.numberPointsSampledWaveforms);
    }

    // The left and right limits of a piecewise-linear waveform at `time`, inside its time axis: a vertical
    // edge (repeated time) has a value on each side, any other instant one value.
    static std::pair<double, double> waveform_limits_at(const std::vector<double>& time, const std::vector<double>& data, double instant, double tolerance) {
        auto first = std::lower_bound(time.begin(), time.end(), instant - tolerance);
        auto last = std::upper_bound(time.begin(), time.end(), instant + tolerance);
        if (first != last) {
            return {data[first - time.begin()], data[(last - time.begin()) - 1]};
        }
        if (first == time.begin() || first == time.end()) {
            Types::fail(ErrorCode::INVALID_INPUT, "remove_resistive_drop: instant " + fourier::format_quantity(instant, "s") +
                                        " is outside the waveform's time axis");
        }
        size_t after = first - time.begin();
        size_t before = after - 1;
        double fraction = (instant - time[before]) / (time[after] - time[before]);
        double value = data[before] + fraction * (data[after] - data[before]);
        return {value, value};
    }

    // The same limits for a periodic waveform at any instant: `instant` is mapped into the waveform's own
    // period [t0, t0 + period], and the stretch between its last knot and t0 + period (an axis that stops
    // one sample short of the period) runs linearly back to its first value. At the period boundary the
    // left limit is the end of the period and the right limit its start.
    static std::pair<double, double> periodic_waveform_limits_at(const std::vector<double>& time, const std::vector<double>& data, double instant,
                                                          double period, double tolerance) {
        auto limits_at_shift = [&](double shift) -> std::pair<double, double> {
            double mapped = time.front() + shift;
            if (mapped <= time.back() + tolerance) {
                return waveform_limits_at(time, data, std::min(mapped, time.back()), tolerance);
            }
            double fraction = (mapped - time.back()) / (time.front() + period - time.back());
            double value = data.back() + fraction * (data.front() - data.back());
            return {value, value};
        };
        double shift = std::fmod(instant - time.front(), period);
        if (shift < 0) {
            shift += period;
        }
        if (period - shift <= tolerance) {
            shift = 0;
        }
        if (shift <= tolerance) {
            auto start = limits_at_shift(0);
            auto end = limits_at_shift(period);
            return {end.first, start.second};
        }
        return limits_at_shift(shift);
    }

    // get_switching_frequency of a record: its switching cycles' rate, rounded to a harmonic of the frequency, or the frequency
    // itself when it shows no switching cycles.
    static double record_switching_frequency(const std::vector<double>& time, const std::vector<double>& data, double frequency) {
        auto valleys = Signals<Types>::find_switching_cycle_valleys(time, data);
        if (!valleys) {
            return frequency;
        }
        // One switching period per cycle, as the core-loss split reads them (regularize_switching_cycle_valleys, ABT #2522,
        // Alf 2026-11-27). Each regularized cycle then rounds to one median period below; the rounding stays for a cycle
        // whose neighbours' mean (the regularization's yardstick) differs from the record's median.
        valleys = Signals<Types>::regularize_switching_cycle_valleys(time, data, valleys.value());
        // The record's switching rate is its number of cycles over their span. A cycle in which the line
        // outran the ripple, so that it shows no valley, appears as one cycle twice the usual length: each
        // cycle counts as its length in typical cycles (the median one), rounded. A periodic record switches
        // at a harmonic of its period, so the rate is the nearest one: the cycles are bounded by samples, so
        // their span is off by up to a sample at each end.
        std::vector<double> durations;
        for (size_t cycleIndex = 0; cycleIndex + 1 < valleys->size(); ++cycleIndex) {
            durations.push_back(time[(*valleys)[cycleIndex + 1]] - time[(*valleys)[cycleIndex]]);
        }
        auto sortedDurations = durations;
        std::nth_element(sortedDurations.begin(), sortedDurations.begin() + sortedDurations.size() / 2, sortedDurations.end());
        double typicalDuration = sortedDurations[sortedDurations.size() / 2];
        double numberCycles = 0;
        for (auto duration : durations) {
            numberCycles += std::max(1.0, std::round(duration / typicalDuration));
        }
        double cyclesSpan = time[valleys->back()] - time[valleys->front()];
        double cycleRate = numberCycles / cyclesSpan;
        return std::round(cycleRate / frequency) * frequency;
    }
};

// ---------------------------------------------------------------------------
// Waveforms: creating, sampling, recognising, Fourier series, processed data.
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Waveform-shape helpers (public; ported from Inputs).
// ---------------------------------------------------------------------------
template <class Types>
bool Signals<Types>::is_waveform_imported(const Waveform& waveform, size_t numberPointsSampledWaveforms) {
    if (!waveform.get_time()) {
        return false;
    }
    else {
        return waveform.get_data().size() > numberPointsSampledWaveforms;
    }
}

template <class Types>
bool Signals<Types>::is_waveform_sampled(const Waveform& waveform, size_t numberPointsSampledWaveforms) {
    // get_time() returns the optional BY VALUE (a copy of the whole axis), so it is asked once: this is
    // is_waveform_imported's test (a time axis, more samples than the sampler's) written out.
    if (!waveform.get_time()) {
        return false;
    }
    else if (waveform.get_data().size() > numberPointsSampledWaveforms) {
        return Helpers::size_is_power_of_2(waveform.get_data().size());
    }
    else {
        return waveform.get_data().size() == numberPointsSampledWaveforms;
    }
}

template <class Types>
double Signals<Types>::calculate_swing_centre(const ProcessedWaveform& processed) {
    const auto label = processed.get_label();
    switch (label) {
        case WaveformLabel::TRIANGULAR:
        case WaveformLabel::RECTANGULAR:
        case WaveformLabel::SECONDARY_RECTANGULAR:
        case WaveformLabel::SINUSOIDAL:
        case WaveformLabel::CUSTOM:
            break;
        default:
            return processed.get_offset();
    }
    if (processed.get_positive_peak() && processed.get_negative_peak()) {
        return (processed.get_positive_peak().value() + processed.get_negative_peak().value()) / 2;
    }
    // No peaks: the processed data was given, not measured, and the label's shape fixes the midpoint.
    switch (label) {
        case WaveformLabel::TRIANGULAR:
        case WaveformLabel::SINUSOIDAL:
            return processed.get_offset();
        case WaveformLabel::RECTANGULAR:
        case WaveformLabel::SECONDARY_RECTANGULAR: {
            if (!processed.get_peak_to_peak() || !processed.get_duty_cycle()) {
                Types::fail(ErrorCode::MISSING_DATA,
                    "The swing centre of a rectangular processed waveform without its peaks needs its peak to peak and duty cycle");
            }
            // create_waveform's rectangle: max = pp (1 - d) + offset, min = -pp d + offset (mirrored for the secondary).
            double halfSpan = processed.get_peak_to_peak().value() * (0.5 - processed.get_duty_cycle().value());
            return label == WaveformLabel::RECTANGULAR ? processed.get_offset() + halfSpan : processed.get_offset() - halfSpan;
        }
        default:
            Types::fail(ErrorCode::MISSING_DATA,
                "The swing centre of a custom processed waveform needs its positive and negative peaks: a custom shape is only known from its data");
    }
}

template <class Types>
double Signals<Types>::calculate_swing_centre(const SignalDescriptor& signal) {
    if (!signal.get_processed()) {
        Types::fail(ErrorCode::MISSING_DATA, "The swing centre of a signal needs its processed data");
    }
    const auto processed = signal.get_processed().value();  // get_processed returns a copy
    const bool hasPeaks = processed.get_positive_peak() && processed.get_negative_peak();
    if (processed.get_label() == WaveformLabel::CUSTOM && !hasPeaks && signal.get_waveform() &&
        !signal.get_waveform()->get_data().empty()) {
        const auto data = signal.get_waveform()->get_data();
        return (*std::max_element(data.begin(), data.end()) + *std::min_element(data.begin(), data.end())) / 2;
    }
    return calculate_swing_centre(processed);
}

template <class Types>
double Signals<Types>::calculate_ac_amplitude(const SignalDescriptor& signal) {
    if (!signal.get_processed()) {
        Types::fail(ErrorCode::MISSING_DATA, "The AC amplitude of a signal needs its processed data");
    }
    const auto processed = signal.get_processed().value();  // get_processed returns a copy
    if (processed.get_peak_to_peak()) {
        return processed.get_peak_to_peak().value() / 2;
    }
    if (!processed.get_peak()) {
        Types::fail(ErrorCode::MISSING_DATA, "The AC amplitude of a signal needs its processed peak to peak or its peak");
    }
    return processed.get_peak().value() - std::fabs(calculate_swing_centre(signal));
}

template <class Types>
auto Signals<Types>::compress_waveform(const Waveform& waveform, std::optional<double> frequency) -> Waveform {
    using CompressEntry = typename Helpers::CompressEntry;
    using WaveformKey = typename Helpers::WaveformKey;
    thread_local WaveformMemo<CompressEntry> memo{32, kWaveformMemoBytes};
    const bool memoized = !compressMemoBypassed;
    const size_t hash = memoized ? Helpers::waveform_bits_hash(waveform) : 0;
    if (memoized) {
        if (auto hit = memo.find(hash, [&](const CompressEntry& entry) {
                return same_bits(entry.frequency, frequency) && entry.waveform.matches(waveform);
            })) {
            return hit->value;
        }
    }
    Waveform computed = [&]() -> Waveform {
        Waveform compressedWaveform;
        auto data = waveform.get_data();
        if (data.size() < 2) {
            return waveform;
        }
        auto time = waveform.get_time().value();
        if (time.size() < 2) {
            return waveform;
        }
        // An open axis is closed periodically with the first sample one step after the last. A closed
        // axis already reaches t0 + T: closing it again made the result span T + dt (ABT #1467).
        // Only an axis recognised as closed (it spans the period within the sampler's 0.1 %, and is
        // nearer to it than its one-step extension) loses the closing point. An axis that spans
        // something else is not judged here: compressing is not where a record is validated.
        bool openAxis = true;
        if (frequency) {
            if (!std::isfinite(frequency.value()) || frequency.value() <= 0) {
                throw std::invalid_argument("compress_waveform needs a positive excitation frequency to tell a closed time axis from an open one, got " + std::to_string(frequency.value()));
            }
            const double expectedPeriod = 1.0 / frequency.value();
            const double span = time.back() - time.front();
            const double lastStep = time[time.size() - 1] - time[time.size() - 2];
            const double closedError = std::fabs(span - expectedPeriod);
            const double openError = std::fabs(span + lastStep - expectedPeriod);
            openAxis = !(closedError <= 1e-3 * expectedPeriod && closedError <= openError);
        }
        if (openAxis) {
            data.push_back(data[0]);
            time.push_back(time[time.size() - 1] + (time[time.size() - 1] - time[time.size() - 2]));
        }
        std::vector<double> compressedData;
        std::vector<double> compressedTime;
        double previousSlope = DBL_MAX;
        for (size_t i = 0; i < data.size() - 1; ++i){
            // FIXED: BUG-01 — Guard against division by zero on identical time points
            double slope;
            if (time[i + 1] == time[i]) {
                slope = (data[i + 1] >= data[i]) ? DBL_MAX : -DBL_MAX;
            } else {
                slope = (data[i + 1] - data[i]) / (time[i + 1] - time[i]);
            }

            // Emit point if: (1) discontinuity, OR (2) slope changes significantly
            bool isDiscontinuity = (slope == DBL_MAX || slope == -DBL_MAX);
            bool previousWasDiscontinuity = (previousSlope == DBL_MAX || previousSlope == -DBL_MAX);

            // Detect slope change: use relative change if possible, absolute if previous slope is near zero
            bool slopeChanged = false;
            if (!isDiscontinuity && !previousWasDiscontinuity) {
                if (fabs(previousSlope) > 1e-9) {
                    // Non-zero previous slope: use relative change
                    slopeChanged = fabs((slope - previousSlope) / previousSlope) > 0.01;
                } else {
                    // Previous slope near zero: use absolute change
                    slopeChanged = fabs(slope) > 1e-9;
                }
            }
            if (isDiscontinuity || previousWasDiscontinuity || slopeChanged) {
                compressedData.push_back(data[i]);
                compressedTime.push_back(time[i]);
            }
            previousSlope = slope;
        }
        compressedData.push_back(data.back());
        compressedTime.push_back(time.back());
        compressedWaveform.set_data(compressedData);
        compressedWaveform.set_time(compressedTime);
        if (waveform.get_ancillary_label()) {
            compressedWaveform.set_ancillary_label(waveform.get_ancillary_label().value());
        }
        return compressedWaveform;
    }();
    if (!memoized) {
        return computed;
    }
    WaveformKey key(waveform);
    size_t bytes = sizeof(CompressEntry) + key.bytes() + Helpers::waveform_bytes(computed);
    memo.insert(hash, CompressEntry{std::move(key), frequency, computed, bytes});
    return computed;
}

template <class Types>
double Signals<Types>::try_guess_duty_cycle(const Waveform& waveform, WaveformLabel label, double frequency, size_t numberPointsSampledWaveforms) {
    // This reads vertex indices off whatever it is handed, which may be a compressed copy of a
    // labelled waveform: those indices must exist. Whether the shape as given is the label's
    // is checked where the given waveform is known (calculate_basic_processed_data).
    Helpers::throw_if_label_reads_past_the_end(waveform, label);
    if (label != WaveformLabel::CUSTOM) {
        switch(label) {
            case WaveformLabel::TRIANGULAR: {
                if (waveform.get_time()->size() == 3) {
                    return (waveform.get_time().value()[1] - waveform.get_time()->front()) / (waveform.get_time()->back() - waveform.get_time()->front());
                }
                else if (waveform.get_time()->size() == 4) {
                    return ((waveform.get_time().value()[1] + waveform.get_time().value()[2]) / 2 - waveform.get_time()->front()) / (waveform.get_time()->back() - waveform.get_time()->front());
                }
                // A MEASURED triangle keeps far more than four vertices, and
                // breaking here dropped it through to the mid-level crossing —
                // which reports 0.5 for every triangle whatever its ramps, so a
                // 0.1-duty measurement and a 0.8-duty one came back identical.
                return Helpers::triangle_duty_from_samples(waveform);
            }
            case WaveformLabel::UNIPOLAR_TRIANGULAR: {
                return (waveform.get_time().value()[1] - waveform.get_time()->front()) / (waveform.get_time()->back() - waveform.get_time()->front());
            }
            case WaveformLabel::RECTANGULAR: {
                return (waveform.get_time().value()[2] - waveform.get_time()->front()) / (waveform.get_time()->back() - waveform.get_time()->front());
            }
            case WaveformLabel::UNIPOLAR_RECTANGULAR: {
                return (waveform.get_time().value()[2] - waveform.get_time()->front()) / (waveform.get_time()->back() - waveform.get_time()->front());
            }
            case WaveformLabel::BIPOLAR_RECTANGULAR: {
                return (waveform.get_time().value()[3] - waveform.get_time().value()[2]) / (waveform.get_time()->back() - waveform.get_time()->front());
            }
            case WaveformLabel::BIPOLAR_TRIANGULAR: {
                return (waveform.get_time().value()[2] - waveform.get_time().value()[1]) / (waveform.get_time()->back() - waveform.get_time()->front());
            }
            case WaveformLabel::FLYBACK_PRIMARY:{
                if (waveform.get_time()->size() == 4) {
                    return (waveform.get_time().value()[1] - waveform.get_time()->front()) / (waveform.get_time()->back() - waveform.get_time()->front());
                }
                else if (waveform.get_time()->size() == 5) {
                    return (waveform.get_time().value()[2] - waveform.get_time()->front()) / (waveform.get_time()->back() - waveform.get_time()->front());
                }
                break;
            }
            case WaveformLabel::FLYBACK_SECONDARY:{
                if (waveform.get_time()->size() == 4) {
                    return (waveform.get_time().value()[1] - waveform.get_time()->front()) / (waveform.get_time()->back() - waveform.get_time()->front());
                }
                else if (waveform.get_time()->size() == 5) {
                    return (waveform.get_time().value()[2] - waveform.get_time()->front()) / (waveform.get_time()->back() - waveform.get_time()->front());
                }
                break;
            }
            case WaveformLabel::SINUSOIDAL: {
                return 0.5;
            }
            default:
                break;
            }
    }

    if (!is_waveform_sampled(waveform, numberPointsSampledWaveforms)) {
        if (waveform.get_time() && waveform.get_time()->size() >= 3) {
            // A handful of vertices is an analytical shape described by its corner
            // times — read the duty straight off them.
            auto timeVec = waveform.get_time().value();
            auto dataVec = waveform.get_data();
            double totalPeriod = timeVec.back() - timeVec.front();
            if (totalPeriod > 0) {
                if (dataVec.size() == 3) {
                    // 3-point triangular: peak at middle time point
                    return Helpers::roundFloat((timeVec[1] - timeVec[0]) / totalPeriod, 2);
                }
                else if (dataVec.size() == 4) {
                    // 4-point waveform: duty cycle from average of middle two points
                    return Helpers::roundFloat(((timeVec[1] + timeVec[2]) / 2 - timeVec[0]) / totalPeriod, 2);
                }
                else if (dataVec.size() == 5) {
                    // 5-point rectangular: time from point 0 to 2 over total
                    return Helpers::roundFloat((timeVec[2] - timeVec[0]) / totalPeriod, 2);
                }
            }
        }
    }

    // Anything with more vertices than a named shape — i.e. real imported or
    // simulated data — gets MEASURED from the samples.
    //
    // This is where three unconditional `return 0.5` defaults used to sit (no
    // frequency / degenerate period / "cannot compute duty cycle for arbitrary
    // waveforms"), which is what showed a 21%-duty FlyBuck switch node as 50%
    // (ABT #602). The old second-difference heuristic that followed them derived
    // the duty from an index into `data` divided by numberPointsSampledWaveforms,
    // a 128-vs-512 mismatch for imported waveforms, and thresholded at 5% of the
    // maximum, which returns duty = 1 for any DC-biased signal.
    return Helpers::measure_duty_cycle_from_samples(waveform);
}

template <class Types>
auto Signals<Types>::try_guess_waveform_label(const Waveform& waveform, size_t numberPointsSampledWaveforms) -> WaveformLabel {
    if (waveform.get_ancillary_label()) {
        return waveform.get_ancillary_label().value();
    }
    if (is_waveform_sampled(waveform, numberPointsSampledWaveforms)) {
        return Helpers::guess_waveform_label(waveform, compress_waveform(waveform), numberPointsSampledWaveforms);
    }
    return Helpers::guess_waveform_label(waveform, waveform, numberPointsSampledWaveforms);
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------
template <class Types>
auto Signals<Types>::create_waveform(ProcessedWaveform processed, double frequency, size_t numberPointsSampledWaveforms) -> Waveform {
    if (!processed.get_peak_to_peak()) {
        Types::fail(ErrorCode::MISSING_DATA, "Signal is missing peak to peak");
    }

    auto label = processed.get_label();
    auto peakToPeak = processed.get_peak_to_peak().value();
    auto offset = processed.get_offset();
    double dutyCycle = 0.5;
    if (processed.get_duty_cycle()) {
        dutyCycle = processed.get_duty_cycle().value();
    }
    double deadTime = 0;
    if (processed.get_dead_time()) {
        deadTime = processed.get_dead_time().value();
    }

    return create_waveform(label, peakToPeak, frequency, dutyCycle, offset, deadTime, 0, 0, numberPointsSampledWaveforms);
}

template <class Types>
auto Signals<Types>::create_waveform(WaveformLabel label, double peakToPeak, double frequency, double dutyCycle, double offset, double deadTime, double skew, double phase, size_t numberPointsSampledWaveforms) -> Waveform {
    Waveform waveform;
    std::vector<double> data;
    std::vector<double> time;
    double period = 1 / frequency;

    switch (label) {
        case WaveformLabel::TRIANGULAR: {
            double max = peakToPeak / 2 + offset;
            double min = -peakToPeak / 2 + offset;
            double dc = dutyCycle * period;
            data = {min, max, min};
            time = {0, dc, period};
            break;
        }
        case WaveformLabel::TRIANGULAR_WITH_DEADTIME: {
            double max = peakToPeak / 2 + offset;
            double min = -peakToPeak / 2 + offset;
            double dc = dutyCycle * period;
            data = {min, max, min, 0};
            time = {0, dc, period - deadTime, period};
            break;
        }
        case WaveformLabel::UNIPOLAR_TRIANGULAR: {
            double max = peakToPeak + offset;
            double min = offset;
            double dc = dutyCycle * period;
            data = {min, max, min, min};
            time = {0, dc, dc, period};
            break;
        }
        case WaveformLabel::RECTANGULAR: {
            double max = peakToPeak * (1 - dutyCycle) + offset;
            double min = -peakToPeak * dutyCycle + offset;
            double dc = dutyCycle * period;
            data = {min, max, max, min, min};
            time = {0, 0, dc, dc, period};
            break;
        }
        case WaveformLabel::RECTANGULAR_WITH_DEADTIME: {
            double max = peakToPeak * (1 - dutyCycle) + offset;
            double min = -peakToPeak * dutyCycle + offset;
            double dc = dutyCycle * period;
            data = {0, max, max, min, min, 0, 0};
            time = {0, 0, dc, dc, period - deadTime, period - deadTime, period};
            break;
        }
        case WaveformLabel::SECONDARY_RECTANGULAR: {
            double max = -peakToPeak * (1 - dutyCycle) + offset;
            double min = peakToPeak * dutyCycle + offset;
            double dc = dutyCycle * period;
            data = {min, max, max, min, min};
            time = {0, 0, dc, dc, period};
            break;
        }
        case WaveformLabel::SECONDARY_RECTANGULAR_WITH_DEADTIME: {
            double max = -peakToPeak * (1 - dutyCycle) + offset;
            double min = peakToPeak * dutyCycle + offset;
            double dc = dutyCycle * period;
            data = {0, max, max, min, min, 0, 0};
            time = {0, 0, dc, dc, period - deadTime, period - deadTime, period};
            break;
        }
        case WaveformLabel::UNIPOLAR_RECTANGULAR: {
            double max = peakToPeak + offset;
            double min = offset;
            double dc = std::min(0.5, dutyCycle) * period;
            data = {min, max, max, min, min};
            time = {0, 0, dc, dc, period};
            break;
        }
        case WaveformLabel::BIPOLAR_RECTANGULAR: {
            double max = +peakToPeak / 2;
            double min = -peakToPeak / 2;
            double dc = dutyCycle * period;
            data = {0, 0, max, max, 0, 0, min, min, 0, 0};
            time = {0,
                    0.25 * period - dc / 2,
                    0.25 * period - dc / 2,
                    0.25 * period + dc / 2,
                    0.25 * period + dc / 2,
                    0.75 * period - dc / 2,
                    0.75 * period - dc / 2,
                    0.75 * period + dc / 2,
                    0.75 * period + dc / 2,
                    period};
            break;
        }
        case WaveformLabel::BIPOLAR_TRIANGULAR: {
            double max = +peakToPeak / 2;
            double min = -peakToPeak / 2;
            double dc = std::min(0.5, dutyCycle) * period;
            data = {min, min, max, max, min, min};
            time = {0,
                    0.25 * period - dc / 2,
                    0.25 * period + dc / 2,
                    0.75 * period - dc / 2,
                    0.75 * period + dc / 2,
                    period};
            break;
        }
        case WaveformLabel::FLYBACK_PRIMARY:{
            double max = peakToPeak + offset;
            double min = offset;
            double dc = dutyCycle * period;
            data = {0, min, max, 0, 0};
            time = {0, 0, dc, dc, period};
            break;
        }
        case WaveformLabel::FLYBACK_SECONDARY:{
            double max = peakToPeak + offset;
            double min = offset;
            double dc = dutyCycle * period;
            data = {0, 0, max, min, 0};
            time = {0, dc, dc, period, period};
            break;
        }
        case WaveformLabel::FLYBACK_SECONDARY_WITH_DEADTIME:{
            double max = peakToPeak + offset;
            double min = offset;
            double dc = dutyCycle * period;
            data = {0, 0, max, min, 0, 0};
            time = {0, dc, dc, period - deadTime, period - deadTime, period};
            break;
        }
        case WaveformLabel::SINUSOIDAL: {
            for (size_t i = 0; i < numberPointsSampledWaveforms; ++i) {
                double angle = i * 2 * kWaveformPi / (numberPointsSampledWaveforms - 1);
                time.push_back(i * period / (numberPointsSampledWaveforms - 1));
                data.push_back((sin(angle + phase) * peakToPeak / 2) + offset);
            }
            break;
        }
        default:
            break;
    }

    waveform.set_ancillary_label(label);
    waveform.set_data(data);
    waveform.set_time(time);

    if (skew > 0) {
        auto sampledWaveform = calculate_sampled_waveform(waveform, frequency, std::nullopt, numberPointsSampledWaveforms);
        auto timeStep = period / sampledWaveform.get_data().size();
        size_t stepNeededForSkew = round(skew / timeStep);

        auto auxData = sampledWaveform.get_data();
        // FIXED: BUG-05 — Removed period subtraction
        std::rotate(auxData.rbegin(), auxData.rbegin() + stepNeededForSkew, auxData.rend());
        waveform = sampledWaveform;
        waveform.set_data(auxData);
        waveform = compress_waveform(waveform);
    }

    return waveform;
}

template <class Types>
bool Signals<Types>::check_time_axis_spans_one_period(const std::vector<double>& time, double frequency) {
    // The time axis must span the excitation's period, closed ([t0, t0 + T]) or, on a uniform
    // axis, open by one step ([t0, t0 + T - dt], the sampled convention). An axis that covers
    // only part of the period (e.g. a flyback primary given over its on-time alone) or several
    // periods would be stretched or squeezed onto one period, silently changing every harmonic
    // and the duty cycle, so it is rejected. A frequency is required: the axis is checked against
    // it, never taken as the period on its own; 0, NaN, inf and negative throw (ABT #1467).
    if (!std::isfinite(frequency) || frequency <= 0) {
        throw std::invalid_argument("A waveform with a time axis needs the excitation frequency to check that the axis spans one period, got frequency " + std::to_string(frequency));
    }
    if (time.size() < 2) {
        throw std::invalid_argument("A time axis needs at least 2 points, got " + std::to_string(time.size()));
    }
    const double period = time.back() - time.front();
    const double expectedPeriod = 1.0 / frequency;
    const double lastStep = time[time.size() - 1] - time[time.size() - 2];
    bool uniformAxis = lastStep > 0;
    for (size_t index = 1; uniformAxis && index < time.size(); ++index) {
        uniformAxis = std::fabs((time[index] - time[index - 1]) - lastStep) <= 1e-6 * lastStep;
    }
    const double tolerance = 1e-3 * expectedPeriod;
    const double closedError = std::fabs(period - expectedPeriod);
    const double openError = uniformAxis? std::fabs(period + lastStep - expectedPeriod) : std::numeric_limits<double>::infinity();
    if (closedError > tolerance && openError > tolerance) {
        std::ostringstream message;
        message << "A waveform covers " << si_quantity(period, "s") << " (" << time.size() << " points from "
                << si_quantity(time.front(), "s") << " to " << si_quantity(time.back(), "s") << "), but the period of its excitation is "
                << si_quantity(expectedPeriod, "s") << " (" << si_quantity(frequency, "Hz") << "): a waveform must cover exactly one "
                << "period, including the intervals where it is zero. Give one period of the waveform, or correct the frequency";
        throw std::invalid_argument(message.str());
    }
    return openError < closedError;
}

template <class Types>
auto Signals<Types>::calculate_sampled_waveform(Waveform waveform, double frequency, std::optional<size_t> numberPoints, size_t numberPointsSampledWaveforms, std::optional<size_t> maximumNumberPoints) -> Waveform {
    std::vector<double> time;
    auto data = waveform.get_data();
    std::optional<double> openAxisPeriodClosure;

    // Validate input data
    if (data.size() < 2) {
        throw std::invalid_argument("Waveform must have at least 2 data points");
    }

    if (!waveform.get_time()) { // This means the waveform is equidistant
        // Without time data, frequency must be provided
        if (!std::isfinite(frequency) || frequency <= 0) {
            throw std::invalid_argument("Invalid frequency: " + std::to_string(frequency));
        }
        // Reject unreasonably small frequencies (likely uninitialized garbage values)
        // Minimum reasonable frequency is 1 Hz (period = 1 second)
        if (frequency < 1.0) {
            throw std::invalid_argument("Frequency too small (likely uninitialized): " + std::to_string(frequency));
        }
        time = Helpers::linear_spaced_array(0, 1. / Helpers::roundFloat(frequency, 9), data.size());
    }
    else {
        time = waveform.get_time().value();
        if (time.size() != data.size()) {
            throw std::invalid_argument("Waveform has " + std::to_string(data.size()) + " data points but " + std::to_string(time.size()) + " time points");
        }
        // The waveform time data defines the actual period to sample over
        // This ensures the sampled time points fall within the waveform's time range
        double period = (time.back() - time.front());
        if (period <= 0) {
            throw std::invalid_argument("Invalid waveform period: " + std::to_string(period));
        }
        if (check_time_axis_spans_one_period(time, frequency)) {
            // Open axis: the last sample holds until t0 + T, where the next period starts with
            // the first sample. Sampling over the axis alone squeezed the period by one step,
            // (N - 1) / N, on every resampling of an already sampled waveform.
            const double lastStep = time[time.size() - 1] - time[time.size() - 2];
            openAxisPeriodClosure = time.back() + lastStep;
            period += lastStep;
        }
        frequency = 1.0 / period;
        // Validate frequency after inference
        if (!std::isfinite(frequency) || frequency <= 0) {
            throw std::invalid_argument("Invalid frequency derived from waveform: " + std::to_string(frequency));
        }
    }

    size_t numberPointsForSampling = numberPointsSampledWaveforms;
    if (numberPoints) {
        numberPointsForSampling = numberPoints.value();
    }

    if (data.size() > numberPointsForSampling) {
        if (Helpers::is_size_power_of_2(data)) {
            numberPointsForSampling = data.size();
        }
        else {
            numberPointsForSampling = Helpers::round_up_size_to_power_of_2(data.size());
        }
        // A waveform denser than requested is sampled at its own resolution, up to
        // maximumNumberPoints when the caller sets one; never below what was requested.
        if (maximumNumberPoints && numberPointsForSampling > maximumNumberPoints.value()) {
            if ((maximumNumberPoints.value() & (maximumNumberPoints.value() - 1)) != 0) {
                throw std::invalid_argument("maximumNumberPoints must be a power of 2, got " + std::to_string(maximumNumberPoints.value()));
            }
            numberPointsForSampling = std::max(numberPoints.value_or(numberPointsSampledWaveforms), maximumNumberPoints.value());
        }
    }

    auto sampledTime = Helpers::linear_spaced_array(0, 1. / Helpers::roundFloat(frequency, 9), numberPointsForSampling + 1);
    if (openAxisPeriodClosure) {
        // Periodic: the interval after the last sample ends at the first sample of the next period.
        data.push_back(data.front());
        time.push_back(openAxisPeriodClosure.value());
    }

    // The sampled instants increase, and on a time axis that never goes back the segment that
    // holds instant i+1 is never before the one that held instant i: every earlier segment ended
    // before instant i, so it ends before instant i+1 too. The search therefore resumes where the
    // previous one stopped. Restarting it from segment 0 for every sample made this O(N*M) —
    // an LTspice export with 400k points per switching period spent over two minutes here, and
    // the web engine's watchdog killed the import. The result is identical: each instant still
    // lands in the FIRST segment that contains it. A time axis that goes back keeps the full search.
    const bool timeNeverDecreases = std::is_sorted(time.begin(), time.end());
    std::vector<double> sampledData;
    sampledData.reserve(numberPointsForSampling);
    size_t searchStart = 0;

    for (size_t i = 0; i < numberPointsForSampling; i++) {
        bool found = false;
        for (size_t interpIndex = timeNeverDecreases? searchStart : 0; interpIndex < data.size() - 1; interpIndex++) {
            // Skip zero-length segments (where time[i] == time[i+1])
            // These occur in waveforms like FLYBACK_PRIMARY: time = {0, 0, dc, dc, period}
            if (time[interpIndex + 1] == time[interpIndex]) {
                // If sampled time is exactly at this zero-length segment, use the data value
                if (sampledTime[i] == time[interpIndex]) {
                    sampledData.push_back(data[interpIndex]);
                    searchStart = interpIndex;
                    found = true;
                    break;
                }
                // Otherwise skip this zero-length segment
                continue;
            }

            // For non-zero-length segments, check if sampled time falls within [start, end]
            // Use inclusive checks to handle edge cases properly
            if (time[interpIndex] <= sampledTime[i] && sampledTime[i] <= time[interpIndex + 1]) {
                double proportion = (sampledTime[i] - time[interpIndex]) / (time[interpIndex + 1] - time[interpIndex]);
                double interpPoint = kWaveformLerp(data[interpIndex], data[interpIndex + 1], proportion);
                sampledData.push_back(interpPoint);
                searchStart = interpIndex;
                found = true;
                break;
            }
        }
        if (!found) {
            throw std::invalid_argument("Error while sampling waveform in point: " + std::to_string(i));
        }
    }

    if (sampledData.size() != numberPointsForSampling) {
        throw std::invalid_argument("Wrong number of sampled points");
    }

    sampledTime.pop_back();

    Waveform sampledWaveform;
    sampledWaveform.set_data(sampledData);
    sampledWaveform.set_time(sampledTime);
    if (waveform.get_ancillary_label()) {
        sampledWaveform.set_ancillary_label(waveform.get_ancillary_label().value());
    }
    return sampledWaveform;
}

template <class Types>
std::vector<std::complex<double>> Signals<Types>::calculate_exact_fourier_coefficients(const std::vector<double>& time, const std::vector<double>& data, size_t numberHarmonics) {
    if (time.size() != data.size()) {
        Types::fail(ErrorCode::INVALID_INPUT, "Exact Fourier coefficients: the waveform has " + std::to_string(time.size()) +
                                    " time values but " + std::to_string(data.size()) + " data values");
    }
    if (data.size() < 2) {
        Types::fail(ErrorCode::INVALID_INPUT, "Exact Fourier coefficients: a piecewise-linear waveform needs at least 2 knots");
    }
    for (size_t i = 0; i < data.size(); ++i) {
        if (!std::isfinite(time[i]) || !std::isfinite(data[i])) {
            Types::fail(ErrorCode::INVALID_INPUT, "Exact Fourier coefficients: knot " + std::to_string(i) + " is not finite");
        }
        if (i > 0 && time[i] < time[i - 1]) {
            Types::fail(ErrorCode::INVALID_INPUT, "Exact Fourier coefficients: time runs backwards at knot " + std::to_string(i) +
                                        " (" + std::to_string(time[i - 1]) + " s -> " + std::to_string(time[i]) + " s)");
        }
    }
    const double t0 = time.front();
    const double period = time.back() - t0;
    if (!(period > 0)) {
        Types::fail(ErrorCode::INVALID_INPUT, "Exact Fourier coefficients: the knots span no time, period = " + std::to_string(period));
    }

    // Every segment, including the closing one from the last knot back to the first value one
    // period later (a step, as the last knot sits at t0 + period), as (dv, dt, t_mid - t0).
    // Segments with dv = 0 add nothing to the derivative, so flat stretches and repeated
    // samples drop out here.
    struct Segment { double dv; double dt; double mid; };
    std::vector<Segment> segments;
    segments.reserve(data.size());
    double integral = 0;
    for (size_t i = 0; i + 1 < data.size(); ++i) {
        double dt = time[i + 1] - time[i];
        double dv = data[i + 1] - data[i];
        integral += 0.5 * (data[i] + data[i + 1]) * dt;
        if (dv != 0) {
            segments.push_back({dv, dt, 0.5 * (time[i] + time[i + 1]) - t0});
        }
    }
    if (data.front() != data.back()) {
        segments.push_back({data.front() - data.back(), 0.0, period});
    }

    std::vector<std::complex<double>> coefficients(numberHarmonics + 1);
    coefficients[0] = integral / period;
    if (numberHarmonics == 0 || segments.empty()) {
        return coefficients;
    }

    // c_k = 1/T int x e^{-j w t} dt = 1/(T j w) int e^{-j w t} dx (by parts, periodic x),
    // and a linear segment gives int e^{-j w t} dx = dv e^{-j w t_mid} sinc(w dt / 2),
    // which tends to the step's dv e^{-j w t} as dt -> 0. With w = 2 pi k / T,
    // 1/(T j w) = -j / (2 pi k). The k-th powers of each segment's two phasors come from a
    // running product, so the loop costs two complex products per segment and harmonic.
    const double w1 = 2 * kWaveformPi / period;
    std::vector<std::complex<double>> midPhasorStep(segments.size()), midPhasor(segments.size());
    std::vector<std::complex<double>> halfWidthPhasorStep(segments.size()), halfWidthPhasor(segments.size());
    for (size_t s = 0; s < segments.size(); ++s) {
        midPhasorStep[s] = std::polar(1.0, -w1 * segments[s].mid);
        midPhasor[s] = 1.0;
        halfWidthPhasorStep[s] = std::polar(1.0, 0.5 * w1 * segments[s].dt);
        halfWidthPhasor[s] = 1.0;
    }
    for (size_t k = 1; k <= numberHarmonics; ++k) {
        const double kDouble = static_cast<double>(k);
        std::complex<double> sum = 0;
        for (size_t s = 0; s < segments.size(); ++s) {
            midPhasor[s] *= midPhasorStep[s];
            halfWidthPhasor[s] *= halfWidthPhasorStep[s];
            double halfAngle = 0.5 * w1 * segments[s].dt * kDouble;
            double sinc = (segments[s].dt == 0) ? 1.0 : halfWidthPhasor[s].imag() / halfAngle;
            sum += segments[s].dv * sinc * midPhasor[s];
        }
        coefficients[k] = std::complex<double>(0, -1.0 / (2 * kWaveformPi * kDouble)) * sum;
    }
    return coefficients;
}

template <class Types>
auto Signals<Types>::calculate_fourier_series(const Waveform& waveform, double frequency, size_t numberPointsSampledWaveforms) -> FourierSeries {
    FourierSeries series;
    if (!waveform.get_time()) {
        // Data only: samples with no knots to be exact about, so this keeps the plain DFT of the
        // samples, harmonics 0..N/2-1. Every path that has knots or a time axis goes through
        // the exact branches below (ABT #1460).
        std::vector<std::complex<double>> data;
        for (std::size_t i = 0; i < waveform.get_data().size(); ++i) {
            data.emplace_back(waveform.get_data()[i]);
        }

        if (data.size() > 0 && ((data.size() & (data.size() - 1)) != 0)) {
            throw std::invalid_argument("Data vector size is not a power of 2: " + std::to_string(data.size()));
        }
        Helpers::fft(data);
        // N is a power of 2, so dividing by it is exact: 2 * (X/N) is bit-identical to (2 X) / N.
        for (size_t i = 0; i < data.size() / 2; ++i) {
            series.coefficients.push_back(data[i] / static_cast<double>(data.size()));
        }
        // Sample 0 sits at t = 0: no rotation is ever applied, the period is only informative.
        series.timeOrigin = 0;
        series.period = 1.0 / frequency;
        return series;
    }

    std::vector<std::complex<double>>& coefficients = series.coefficients;
    {
        // N points count as samples only on a uniform axis. The simulator's 128 samples, resampled
        // over their own span and compressed, come back as 128 uneven knots (autocomplete's
        // magnetizing current): those are knots, and their exact series is below.
        // A uniform axis is read as samples only when it is OPEN ([t0, t0 + N dt), the sampled
        // convention). The same N points on a CLOSED axis ([t0, t0 + T], step T / (N - 1), as
        // stored designs carry them) are N knots: read as samples, their period came out one step
        // long, N T / (N - 1), and a pure sine leaked into every harmonic up to N/2 (ABT #1879).
        // check_time_axis_spans_one_period tells the two apart against the excitation period, and
        // throws for an axis that spans neither.
        const auto time = waveform.get_time().value();
        if (is_waveform_sampled(waveform, numberPointsSampledWaveforms) && Helpers::has_uniform_time_step(time) &&
            check_time_axis_spans_one_period(time, frequency)) {
            coefficients = Helpers::uniform_samples_exact_coefficients(waveform);
            // N open samples: the period is N steps, one more than the axis spans.
            series.timeOrigin = time.front();
            series.period = (time.back() - time.front()) * static_cast<double>(time.size()) / static_cast<double>(time.size() - 1);
        }
        else if (waveform.get_data().size() > numberPointsSampledWaveforms) {
            // Denser than the sampling grid (imports, 2N+1-sample converter models): the exact
            // series of the knots, harmonics 0..M/2 with M the knot count's power of 2 (the
            // resolution they used to be resampled at, so the list keeps its length). The closed
            // form costs O(knots x harmonics) with thousands of both; dense_knots_exact_coefficients
            // gives the same series in O(M log M). Resampling and keeping the samples' interpolant
            // misplaced every knot that fell between two samples, so a harmonic depended on how
            // many knots described the same waveform (ABT #2575).
            std::vector<double> knotTime = time;
            std::vector<double> knotData = waveform.get_data();
            const size_t numberSamples = Helpers::size_is_power_of_2(knotData.size()) ? knotData.size() : Helpers::round_up_size_to_power_of_2(knotData.size());
            if (check_time_axis_spans_one_period(knotTime, frequency)) {
                // Open axis: one more step closes the period on the first knot, as calculate_sampled_waveform does.
                const double lastStep = knotTime[knotTime.size() - 1] - knotTime[knotTime.size() - 2];
                knotTime.push_back(knotTime.back() + lastStep);
                knotData.push_back(knotData.front());
            }
            coefficients = Helpers::dense_knots_exact_coefficients(knotTime, knotData, numberSamples);
            series.timeOrigin = knotTime.front();
            series.period = knotTime.back() - knotTime.front();
        }
        else {
            coefficients = calculate_exact_fourier_coefficients(time, waveform.get_data(), numberPointsSampledWaveforms / 2);
            // Knots: the period is their span (calculate_exact_fourier_coefficients' rule).
            series.timeOrigin = time.front();
            series.period = time.back() - time.front();
        }
    }
    return series;
}

template <class Types>
std::complex<double> Signals<Types>::calculate_harmonic_phasor(const FourierSeries& series, double frequency, double harmonicFrequency) {
    if (!std::isfinite(frequency) || frequency <= 0) {
        Types::fail(ErrorCode::INVALID_INPUT, "Harmonic phasor: the excitation frequency must be positive and finite, got " + std::to_string(frequency));
    }
    if (!std::isfinite(harmonicFrequency) || harmonicFrequency < 0) {
        Types::fail(ErrorCode::INVALID_INPUT, "Harmonic phasor: the harmonic frequency must be non-negative and finite, got " + std::to_string(harmonicFrequency));
    }
    // By index, as calculate_harmonics_data labels harmonic k with k * frequency.
    const double order = harmonicFrequency / frequency;
    const double roundedOrder = std::round(order);
    if (std::fabs(order - roundedOrder) > 1e-6) {
        std::ostringstream message;
        message << std::setprecision(12) << "Harmonic phasor: " << harmonicFrequency << " Hz is not a harmonic of the excitation frequency "
                << frequency << " Hz (order " << order << "), so it has no Fourier coefficient";
        Types::fail(ErrorCode::INVALID_INPUT, message.str());
    }
    const size_t index = static_cast<size_t>(roundedOrder);
    if (index >= series.coefficients.size()) {
        Types::fail(ErrorCode::INVALID_INPUT, "Harmonic phasor: harmonic " + std::to_string(index) + " (" + std::to_string(harmonicFrequency) +
                                    " Hz) is beyond the waveform's Fourier series, which ends at harmonic " + std::to_string(series.coefficients.size() - 1));
    }
    std::complex<double> phasor = index == 0 ? series.coefficients[0] : 2.0 * series.coefficients[index];
    if (index > 0 && series.timeOrigin != 0) {
        if (!(series.period > 0)) {
            Types::fail(ErrorCode::INVALID_INPUT, "Harmonic phasor: the Fourier series has no positive period");
        }
        // c_k is referred to t0: c_k exp(+j k w (t - t0)) = (c_k exp(-j k w t0)) exp(+j k w t).
        phasor *= std::polar(1.0, -2 * kWaveformPi * static_cast<double>(index) * series.timeOrigin / series.period);
    }
    return phasor;
}

template <class Types>
auto Signals<Types>::calculate_waveform_fourier_series(const Waveform& waveform, double frequency, size_t numberPointsSampledWaveforms) -> FourierSeries {
    if (!waveform.get_time()) {
        // The harmonics list of a waveform without a time axis from its sampled version
        // (Inputs::calculate_harmonics_data(waveform, sampledWaveform, f)): the same here.
        auto sampledWaveform = calculate_sampled_waveform(waveform, frequency, std::nullopt, numberPointsSampledWaveforms);
        return calculate_fourier_series(sampledWaveform, frequency, numberPointsSampledWaveforms);
    }
    return calculate_fourier_series(waveform, frequency, numberPointsSampledWaveforms);
}

template <class Types>
std::complex<double> Signals<Types>::calculate_harmonic_phasor(const Waveform& waveform, double frequency, double harmonicFrequency, size_t numberPointsSampledWaveforms) {
    return calculate_harmonic_phasor(calculate_waveform_fourier_series(waveform, frequency, numberPointsSampledWaveforms), frequency, harmonicFrequency);
}

template <class Types>
double Signals<Types>::calculate_largest_harmonic_amplitude(const FourierSeries& series) {
    double largest = 0;
    for (size_t index = 0; index < series.coefficients.size(); ++index) {
        largest = std::max(largest, (index == 0 ? 1.0 : 2.0) * std::abs(series.coefficients[index]));
    }
    return largest;
}

template <class Types>
bool Signals<Types>::is_zero_harmonic(const FourierSeries& series, double listedAmplitude, std::complex<double> phasor) {
    return is_zero_harmonic(calculate_largest_harmonic_amplitude(series), listedAmplitude, phasor);
}

template <class Types>
bool Signals<Types>::is_zero_harmonic(double largestHarmonicAmplitude, double listedAmplitude, std::complex<double> phasor) {
    const double zeroScale = harmonicConsistencyTolerance * largestHarmonicAmplitude;
    return std::fabs(listedAmplitude) < zeroScale && std::abs(phasor) < zeroScale;
}

template <class Types>
bool Signals<Types>::harmonics_are_labelled_by_order(const Harmonics& harmonics, double frequency) {
    if (!std::isfinite(frequency) || frequency <= 0) {
        Types::fail(ErrorCode::INVALID_INPUT, "Harmonics labels: the excitation frequency must be positive and finite, got " + std::to_string(frequency));
    }
    const auto& frequencies = harmonics.get_frequencies();
    // By order, not by position: a trimmed list (calculate_harmonics_data with trimHarmonics) skips orders.
    for (const double harmonicFrequency : frequencies) {
        const double order = harmonicFrequency / frequency;
        if (std::fabs(order - std::round(order)) > 1e-6) {
            return false;
        }
    }
    return true;
}

template <class Types>
auto Signals<Types>::trim_harmonics_by_loss_bound(const Harmonics& harmonics, double harmonicTrimLossShare) -> Harmonics {
    // ABT #3279. The winding-loss rule weighs harmonic h of a winding by w_h = I_h^2 F_R(f_h), F_R Dowell's
    // M' + (m^2 - 1) / 3 D' for its conductor. F_R never decreases with f and grows at most as f^2 (D' ~ x^4 / 6 at low
    // x = h / delta, the steepest of its two terms; M' and D' are slower above), whatever the conductor and its layers:
    //     w_h <= w_r (I_h / I_r)^2 max(1, (f_h / f_r)^2) = w_r p_h / I_r^2,
    // r the largest harmonic. The winding's total is at least w_r, so harmonics whose bounds p_h sum to at most
    // harmonicTrimLossShare x I_r^2 carry at most that share of its AC copper loss, for any conductor. Those are dropped,
    // smallest bound first; DC and the fundamental are always kept.
    const auto& amplitudes = harmonics.get_amplitudes();
    const auto& frequencies = harmonics.get_frequencies();
    if (amplitudes.size() != frequencies.size()) {
        throw std::invalid_argument("trim_harmonics_by_loss_bound: " + std::to_string(amplitudes.size()) + " amplitudes and " +
                                    std::to_string(frequencies.size()) + " frequencies");
    }
    if (!std::isfinite(harmonicTrimLossShare) || harmonicTrimLossShare < 0 || harmonicTrimLossShare >= 1) {
        throw std::invalid_argument("trim_harmonics_by_loss_bound: the loss share must be in [0, 1), got " + std::to_string(harmonicTrimLossShare));
    }
    if (amplitudes.size() <= 2) {
        return harmonics;
    }
    size_t largestIndex = 1;
    for (size_t harmonicIndex = 1; harmonicIndex < amplitudes.size(); ++harmonicIndex) {
        if (amplitudes[harmonicIndex] > amplitudes[largestIndex]) {
            largestIndex = harmonicIndex;
        }
    }
    const double largestAmplitude = amplitudes[largestIndex];
    const double largestFrequency = frequencies[largestIndex];
    std::vector<std::pair<double, size_t>> boundPerHarmonic;
    for (size_t harmonicIndex = 2; harmonicIndex < amplitudes.size(); ++harmonicIndex) {
        double frequencyRatio = largestFrequency > 0 ? frequencies[harmonicIndex] / largestFrequency : 1;
        boundPerHarmonic.push_back({amplitudes[harmonicIndex] * amplitudes[harmonicIndex] * std::max(1.0, frequencyRatio * frequencyRatio), harmonicIndex});
    }
    std::sort(boundPerHarmonic.begin(), boundPerHarmonic.end());
    std::vector<bool> dropped(amplitudes.size(), false);
    double droppedBound = 0;
    for (const auto& [bound, harmonicIndex] : boundPerHarmonic) {
        if (droppedBound + bound > harmonicTrimLossShare * largestAmplitude * largestAmplitude) {
            break;
        }
        droppedBound += bound;
        dropped[harmonicIndex] = true;
    }
    Harmonics trimmed;
    for (size_t harmonicIndex = 0; harmonicIndex < amplitudes.size(); ++harmonicIndex) {
        if (!dropped[harmonicIndex]) {
            trimmed.get_mutable_amplitudes().push_back(amplitudes[harmonicIndex]);
            trimmed.get_mutable_frequencies().push_back(frequencies[harmonicIndex]);
        }
    }
    return trimmed;
}

template <class Types>
auto Signals<Types>::calculate_harmonics_data(const Waveform& waveform, double frequency, bool trimHarmonics, double harmonicTrimLossShare, size_t numberPointsSampledWaveforms) -> Harmonics {
    using HarmonicsEntry = typename Helpers::HarmonicsEntry;
    using WaveformKey = typename Helpers::WaveformKey;
    // Thousands of entries: a line-cycle record's switching cycles are transformed once per loss evaluation.
    thread_local WaveformMemo<HarmonicsEntry> memo{kWaveformMemoCycleEntries, kWaveformMemoBytes};
    const size_t hash = Helpers::waveform_bits_hash(waveform);
    if (auto hit = memo.find(hash, [&](const HarmonicsEntry& entry) {
            return same_bits(entry.frequency, frequency) && entry.trimHarmonics == trimHarmonics &&
                   same_bits(entry.harmonicTrimLossShare, harmonicTrimLossShare) &&
                   entry.numberPointsSampledWaveforms == numberPointsSampledWaveforms && entry.waveform.matches(waveform);
        })) {
        return hit->value;
    }
    Harmonics computed = [&]() -> Harmonics {
        bool isWaveformImported = is_waveform_imported(waveform, numberPointsSampledWaveforms);
        Harmonics harmonics;

        const auto series = calculate_fourier_series(waveform, frequency, numberPointsSampledWaveforms);
        const auto& coefficients = series.coefficients;
        if (!waveform.get_time()) {
            // The plain DFT of the samples, harmonics 0..N/2-1 (amplitude expressions unchanged).
            harmonics.get_mutable_amplitudes().push_back(std::abs(coefficients[0]));
            for (size_t i = 1; i < coefficients.size(); ++i) {
                harmonics.get_mutable_amplitudes().push_back(std::abs(2. * coefficients[i]));
            }
            for (size_t i = 0; i < coefficients.size(); ++i) {
                harmonics.get_mutable_frequencies().push_back(frequency * i);
            }
        }
        else {
            harmonics.get_mutable_amplitudes().push_back(std::abs(coefficients[0]));
            harmonics.get_mutable_frequencies().push_back(0);
            for (size_t k = 1; k < coefficients.size(); ++k) {
                harmonics.get_mutable_amplitudes().push_back(2 * std::abs(coefficients[k]));
                harmonics.get_mutable_frequencies().push_back(frequency * static_cast<double>(k));
            }
        }


        if (isWaveformImported && trimHarmonics) {
            harmonics = trim_harmonics_by_loss_bound(harmonics, harmonicTrimLossShare);
        }

        return harmonics;
    }();
    WaveformKey key(waveform);
    size_t bytes = sizeof(HarmonicsEntry) + key.bytes() +
                   (computed.get_amplitudes().size() + computed.get_frequencies().size()) * sizeof(double);
    memo.insert(hash, HarmonicsEntry{std::move(key), frequency, trimHarmonics, harmonicTrimLossShare, numberPointsSampledWaveforms, computed, bytes});
    return computed;
}

template <class Types>
double Signals<Types>::calculate_harmonics_rms(const Harmonics& harmonics, double minimumFrequency, std::optional<double> harmonicAmplitudeThreshold) {
    if (!std::isfinite(minimumFrequency) || minimumFrequency <= 0) {
        Types::fail(ErrorCode::INVALID_INPUT, "Harmonics RMS: the minimum frequency must be positive and finite, got " + std::to_string(minimumFrequency));
    }
    const auto& amplitudes = harmonics.get_amplitudes();
    const auto& frequencies = harmonics.get_frequencies();
    if (amplitudes.size() != frequencies.size()) {
        Types::fail(ErrorCode::INVALID_INPUT, "Harmonics RMS: the list has " + std::to_string(amplitudes.size()) + " amplitudes but " +
                                    std::to_string(frequencies.size()) + " frequencies");
    }
    if (harmonicAmplitudeThreshold && (!std::isfinite(harmonicAmplitudeThreshold.value()) || harmonicAmplitudeThreshold.value() < 0)) {
        Types::fail(ErrorCode::INVALID_INPUT, "Harmonics RMS: the harmonic amplitude threshold must be non-negative and finite, got " +
                                    std::to_string(harmonicAmplitudeThreshold.value()));
    }
    std::vector<size_t> candidates;
    if (harmonicAmplitudeThreshold) {
        candidates = Helpers::get_main_harmonic_indexes(harmonics, harmonicAmplitudeThreshold.value());
    }
    else {
        candidates.resize(amplitudes.size());
        std::iota(candidates.begin(), candidates.end(), size_t(0));
    }
    double sumOfSquares = 0;
    size_t counted = 0;
    for (size_t index : candidates) {
        if (!std::isfinite(amplitudes[index]) || !std::isfinite(frequencies[index])) {
            Types::fail(ErrorCode::INVALID_INPUT, "Harmonics RMS: harmonic " + std::to_string(index) + " is not finite");
        }
        if (frequencies[index] < minimumFrequency) {
            continue;
        }
        sumOfSquares += amplitudes[index] * amplitudes[index] / 2;
        ++counted;
    }
    if (counted == 0) {
        Types::fail(ErrorCode::HARMONICS_NONE_AT_OR_ABOVE_FREQUENCY,
            "Harmonics RMS: no " + std::string(harmonicAmplitudeThreshold ? "main " : "") + "harmonic at or above " + si_quantity(minimumFrequency, "Hz") +
            " among the " + std::to_string(amplitudes.size()) + " listed");
    }
    return std::sqrt(sumOfSquares);
}

template <class Types>
auto Signals<Types>::calculate_processed_data(SignalDescriptor excitation, Waveform sampledWaveform, bool includeAdvancedData, std::optional<ProcessedWaveform> processed, size_t numberPointsSampledWaveforms) -> ProcessedWaveform {

    auto harmonics = excitation.get_harmonics().value();
    // The label is checked on, and read off, the excitation's waveform as given, not on the
    // sample of it this was handed (ABT #1878).
    return calculate_processed_data(harmonics, sampledWaveform, includeAdvancedData, processed, numberPointsSampledWaveforms,
                                    excitation.get_waveform());
}

template <class Types>
auto Signals<Types>::calculate_basic_processed_data(const Waveform& waveform, size_t numberPointsSampledWaveforms, const std::optional<Waveform>& givenWaveform) -> ProcessedWaveform {
    using BasicProcessedEntry = typename Helpers::BasicProcessedEntry;
    using WaveformKey = typename Helpers::WaveformKey;
    thread_local WaveformMemo<BasicProcessedEntry> memo{kWaveformMemoCycleEntries, kWaveformMemoBytes};
    const size_t hash = Helpers::waveform_bits_hash(waveform);
    if (auto hit = memo.find(hash, [&](const BasicProcessedEntry& entry) {
            return entry.numberPointsSampledWaveforms == numberPointsSampledWaveforms && entry.waveform.matches(waveform) &&
                   Helpers::same_key(entry.givenWaveform, givenWaveform);
        })) {
        return hit->value;
    }
    ProcessedWaveform computed = [&]() -> ProcessedWaveform {
        ProcessedWaveform processed;

        for (size_t i = 0; i < waveform.get_data().size(); ++i) {
            if (std::isnan(waveform.get_data()[i])) {
                throw std::invalid_argument("Waveform data contains NaN");
            }
        }

        // The waveform as given or, when it is sampled, its corners; read by reference, not copied.
        const bool waveformIsSampled = is_waveform_sampled(waveform, numberPointsSampledWaveforms);
        std::optional<Waveform> compressedCopy;
        if (waveformIsSampled) {
            compressMemoBypassed = true;
        try {
            compressedCopy = compress_waveform(waveform);
        } catch (...) {
            compressMemoBypassed = false;
            throw;
        }
        compressMemoBypassed = false;
        }
        const Waveform& compressedWaveform = compressedCopy ? compressedCopy.value() : waveform;

        WaveformLabel label;

        // Hand over the RAW waveform, not the compressed one. try_guess_waveform_label
        // compresses internally for the vertex tests, so those are unaffected, but its
        // fall-through tolerance tests — sine and triangle — need the full samples.
        // Compression deletes points precisely where the signal runs straight, which
        // is where a non-sine keeps its harmonic content, and leaves a mesh whose
        // spacing varies by two orders of magnitude. On that mesh a phase estimate
        // lands 15 degrees out and a distortion measure calls four waveforms in five a
        // sine. On the raw samples both are accurate.
        //
        // Analytical waveforms are unaffected either way: they are not sampled, so
        // compress_waveform returns them unchanged.
        label = Helpers::guess_waveform_label(waveform, compressedWaveform, numberPointsSampledWaveforms);
        processed.set_label(label);

        if (waveformIsSampled) {
            processed.set_average(std::accumulate(std::begin(waveform.get_data()), std::end(waveform.get_data()), 0.0) /
                             waveform.get_data().size());
        }
        else {
            // auto average = calculate_waveform_average(compressedWaveform);
            // processed.set_average(average);
        }

        // ABT #1878 (Alf, 2026-10-16: check before sampling). The label names the shape of the
        // waveform as its producer gave it, so that is the one held to the label's vertex layout,
        // and the label's offset and duty are read off its vertices. A sampled or compressed copy
        // is never held to the layout: a 0.5-duty bipolar rectangle with no dead time compresses
        // from 10 vertices to 6 and is still one. When the given waveform is itself a sample, the
        // label's reads come off its compressed copy, which only has to have the vertices read.
        const Waveform& given = givenWaveform ? givenWaveform.value() : waveform;
        const bool readGivenVertices = given.get_ancillary_label() && given.get_ancillary_label().value() == label &&
                                       !is_waveform_sampled(given, numberPointsSampledWaveforms);
        if (readGivenVertices) {
            Helpers::throw_if_waveform_cannot_be_its_label(given, label);
        }
        const Waveform& labelVertices = readGivenVertices ? given : compressedWaveform;
        double offset = Helpers::calculate_offset(labelVertices, label);
        // Where the offset is the mean (ABT #2718), it is the mean of the waveform as its producer gave it, over its own
        // time axis. The compressed copy of a 128-point sample has its edges quantised to one sample, and its mean was
        // off by up to peak-to-peak / 128 (a balanced 0.25-duty rectangle gave -1/128 of its swing).
        // A waveform that is itself a uniform periodic sample (the sampler's 2^n points over [0, T), its time axis stopping
        // one step short of T) averages as its samples do: the trapezoid over that axis leaves out the closing interval
        // (a sampled 1.2-1.8 A triangle came out at 1.5023 A instead of 1.5 A).
        if (Helpers::offset_is_mean(label)) {
            offset = Signals<Types>::is_waveform_sampled(given, numberPointsSampledWaveforms)
                         ? std::accumulate(given.get_data().begin(), given.get_data().end(), 0.0) / given.get_data().size()
                         : Helpers::waveform_mean(given);
        }
        processed.set_offset(offset);

        processed.set_peak_to_peak(*max_element(compressedWaveform.get_data().begin(), compressedWaveform.get_data().end()) -
                                   *min_element(compressedWaveform.get_data().begin(), compressedWaveform.get_data().end()));

        if (label == WaveformLabel::FLYBACK_PRIMARY ||
            label == WaveformLabel::FLYBACK_SECONDARY) {
            // A flyback waveform's peak-to-peak is its ramp: from the offset (the ramp's start, read off its
            // vertices) to its maximum, as the synthesis above builds it (max = peakToPeak + offset). Its floor
            // between ramps is not part of it. This was max - min - offset, which is the ramp only on a floor
            // at 0: a flux density whose DC point lifted it onto a 0.27 T floor came out at -0.21 T, and iGSE
            // raised that to a fractional power (ABT #1843).
            processed.set_peak_to_peak(*max_element(compressedWaveform.get_data().begin(), compressedWaveform.get_data().end()) - offset);
        }

        double positivePeak = *max_element(compressedWaveform.get_data().begin(), compressedWaveform.get_data().end());
        double negativePeak = *min_element(compressedWaveform.get_data().begin(), compressedWaveform.get_data().end());
        processed.set_peak(std::max(positivePeak, -negativePeak));
        processed.set_positive_peak(positivePeak);
        processed.set_negative_peak(negativePeak);

        // The analytical labels read vertex indices, so they need the COMPRESSED
        // waveform; the measured CUSTOM path wants the raw uniform samples, which
        // compression would thin out.
        processed.set_duty_cycle(label == WaveformLabel::CUSTOM
            ? try_guess_duty_cycle(waveform, label, 0, numberPointsSampledWaveforms)
            : try_guess_duty_cycle(labelVertices, label, 0, numberPointsSampledWaveforms));

        return processed;
    }();
    WaveformKey key(waveform);
    std::optional<WaveformKey> givenKey;
    if (givenWaveform) {
        givenKey.emplace(givenWaveform.value());
    }
    size_t bytes = sizeof(BasicProcessedEntry) + key.bytes() + (givenKey ? givenKey->bytes() : 0);
    memo.insert(hash, BasicProcessedEntry{std::move(key), numberPointsSampledWaveforms, std::move(givenKey), computed, bytes});
    return computed;
}

template <class Types>
auto Signals<Types>::calculate_processed_data(Waveform waveform, double frequency, bool includeAdvancedData, std::optional<ProcessedWaveform> processed, bool trimHarmonics, double harmonicTrimLossShare, size_t numberPointsSampledWaveforms) -> ProcessedWaveform {
    // A frequency is required, never derived from the time axis (ABT #1467).
    if (!std::isfinite(frequency) || frequency <= 0) {
        throw std::invalid_argument("calculate_processed_data needs the excitation frequency, got " + std::to_string(frequency));
    }
    const double frequencyValue = frequency;
    auto sampledWaveform = waveform;
    if (!Helpers::is_size_power_of_2(waveform.get_data())) {
        sampledWaveform = calculate_sampled_waveform(waveform, frequencyValue, std::nullopt, numberPointsSampledWaveforms);
    }
    // Harmonics from the knots themselves when there is a time axis: exact, no sampling (ABT #1460).
    auto harmonics = calculate_harmonics_data(waveform.get_time() ? waveform : sampledWaveform, frequencyValue, trimHarmonics, harmonicTrimLossShare, numberPointsSampledWaveforms);
    return calculate_processed_data(harmonics, waveform, includeAdvancedData, processed, numberPointsSampledWaveforms);
}

template <class Types>
auto Signals<Types>::calculate_processed_data(Harmonics harmonics, Waveform waveform, bool includeAdvancedData, std::optional<ProcessedWaveform> processed, size_t numberPointsSampledWaveforms, std::optional<Waveform> givenWaveform) -> ProcessedWaveform {
    using ProcessedEntry = typename Helpers::ProcessedEntry;
    using WaveformKey = typename Helpers::WaveformKey;
    // Exact memo (ABT #2160), for the calls that compute the processed data from scratch (no `processed` handed in):
    // a magnetizing current's processed data is computed once where it is integrated and again, from the same
    // harmonics and samples, by the caller that stores it. The key is every argument, bit for bit.
    thread_local WaveformMemo<ProcessedEntry> memo{64, kWaveformMemoBytes};
    std::optional<size_t> hash;
    if (!processed) {
        hash = Helpers::waveform_bits_hash(waveform);
        if (auto hit = memo.find(hash.value(), [&](const ProcessedEntry& entry) {
                return entry.includeAdvancedData == includeAdvancedData && entry.numberPointsSampledWaveforms == numberPointsSampledWaveforms &&
                       same_bits(entry.harmonicsAmplitudes, harmonics.get_amplitudes()) && same_bits(entry.harmonicsFrequencies, harmonics.get_frequencies()) &&
                       entry.waveform.matches(waveform) && Helpers::same_key(entry.givenWaveform, givenWaveform);
            })) {
            return hit->value;
        }
    }
    auto sampledDataToProcess = waveform;

    if (waveform.get_time() && waveform.get_data().size() < numberPointsSampledWaveforms) {
        auto frequency = harmonics.get_frequencies()[1];
        sampledDataToProcess = calculate_sampled_waveform(waveform, frequency, std::nullopt, numberPointsSampledWaveforms);
    }

    ProcessedWaveform processedResult;
    if (processed) {
        processedResult = processed.value();
    }
    else {
        processedResult = calculate_basic_processed_data(sampledDataToProcess, numberPointsSampledWaveforms, givenWaveform ? givenWaveform.value() : waveform);
    }

    {
        // calculate_waveform_average dereferences waveform.get_time() (UB for a data-only
        // waveform, which the schema allows) — for those, average the resampled uniform
        // waveform instead, same as the sampled branch.
        if (is_waveform_sampled(waveform, numberPointsSampledWaveforms) || !waveform.get_time()) {
            processedResult.set_average(std::accumulate(std::begin(sampledDataToProcess.get_data()), std::end(sampledDataToProcess.get_data()), 0.0) /
                             sampledDataToProcess.get_data().size());
        }
        else {
            auto average = calculate_waveform_average(waveform);
            processedResult.set_average(average);
        }
    }

    if (includeAdvancedData) {
        {
            double effectiveFrequency = 0;
            std::vector<double> dividend;
            std::vector<double> divisor;

            for (size_t i = 0; i < harmonics.get_amplitudes().size(); ++i) {
                double dataSquared = pow(harmonics.get_amplitudes()[i], 2);
                double timeSquared = pow(harmonics.get_frequencies()[i], 2);
                dividend.push_back(dataSquared * timeSquared);
                divisor.push_back(dataSquared);
            }
            double sumDivisor = std::reduce(divisor.begin(), divisor.end());
            if (sumDivisor > 0)
                effectiveFrequency = sqrt(std::reduce(dividend.begin(), dividend.end()) / sumDivisor);

            processedResult.set_effective_frequency(effectiveFrequency);
        }
        {
            double effectiveFrequency = 0;
            std::vector<double> dividend;
            std::vector<double> divisor;

            for (size_t i = 1; i < harmonics.get_amplitudes().size(); ++i) {
                double dataSquared = pow(harmonics.get_amplitudes()[i], 2);
                double timeSquared = pow(harmonics.get_frequencies()[i], 2);
                dividend.push_back(dataSquared * timeSquared);
                divisor.push_back(dataSquared);
            }
            double sumDivisor = std::reduce(divisor.begin(), divisor.end());
            if (sumDivisor > 0)
                effectiveFrequency = sqrt(std::reduce(dividend.begin(), dividend.end()) / sumDivisor);

            processedResult.set_ac_effective_frequency(effectiveFrequency);
        }
        {
            double rms = 0.0;
            for (int i = 0; i < int(sampledDataToProcess.get_data().size()); ++i) {
                rms += sampledDataToProcess.get_data()[i] * sampledDataToProcess.get_data()[i];
            }
            rms /= sampledDataToProcess.get_data().size();
            rms = sqrt(rms);
            processedResult.set_rms(rms);
        }
        {
            std::vector<double> dividend;
            double divisor = harmonics.get_amplitudes()[1];
            double thd = 0;
            for (size_t i = 2; i < harmonics.get_amplitudes().size(); ++i) {
                dividend.push_back(pow(harmonics.get_amplitudes()[i], 2));
            }

            if (divisor > 0)
                thd = sqrt(std::reduce(dividend.begin(), dividend.end())) / divisor;
            processedResult.set_thd(thd);
        }
    }

    if (hash) {
        WaveformKey key(waveform);
        std::optional<WaveformKey> givenKey;
        if (givenWaveform) {
            givenKey.emplace(givenWaveform.value());
        }
        size_t bytes = sizeof(ProcessedEntry) + key.bytes() + (givenKey ? givenKey->bytes() : 0) +
                       (harmonics.get_amplitudes().size() + harmonics.get_frequencies().size()) * sizeof(double);
        memo.insert(hash.value(), ProcessedEntry{harmonics.get_amplitudes(), harmonics.get_frequencies(), std::move(key), includeAdvancedData,
                                                 numberPointsSampledWaveforms, std::move(givenKey), processedResult, bytes});
    }
    return processedResult;
}

template <class Types>
auto Signals<Types>::complete_excitation(Waveform currentWaveform, Waveform voltageWaveform, double switchingFrequency, std::string name, bool trimHarmonics, double harmonicTrimLossShare, size_t numberPointsSampledWaveforms) -> OperatingPointExcitation {
    if (switchingFrequency <= 0 || !std::isfinite(switchingFrequency)) {
        throw std::invalid_argument("complete_excitation: Invalid switchingFrequency: " + std::to_string(switchingFrequency));
    }

    OperatingPointExcitation excitation;
    excitation.set_frequency(switchingFrequency);

    SignalDescriptor current;
    auto currentProcessed = calculate_processed_data(currentWaveform, switchingFrequency, true, std::nullopt, trimHarmonics, harmonicTrimLossShare, numberPointsSampledWaveforms);
    auto sampledCurrentWaveform = calculate_sampled_waveform(currentWaveform, switchingFrequency, std::nullopt, numberPointsSampledWaveforms);
    auto currentHarmonics = calculate_harmonics_data(currentWaveform.get_time() ? currentWaveform : sampledCurrentWaveform, switchingFrequency, trimHarmonics, harmonicTrimLossShare, numberPointsSampledWaveforms);
    // Store the resampled (power-of-2) waveform so downstream consumers
    // (MagnetizingInductance, harmonics derivation, FFT-based pipelines)
    // get the standardized waveform contract the callers expect. The raw
    // analytical waveform is not necessarily a power-of-2 length (e.g.
    // DAB/PSFB/PSHB use 2*N+1 = 513 samples, AHB has variable size due to
    // discontinuity duplicates), and the size-check gates in
    // MagnetizingInductance.cpp would otherwise throw.
    current.set_waveform(sampledCurrentWaveform);
    current.set_processed(currentProcessed);
    current.set_harmonics(currentHarmonics);
    excitation.set_current(current);
    SignalDescriptor voltage;
    auto voltageProcessed = calculate_processed_data(voltageWaveform, switchingFrequency, true, std::nullopt, trimHarmonics, harmonicTrimLossShare, numberPointsSampledWaveforms);
    auto sampledVoltageWaveform = calculate_sampled_waveform(voltageWaveform, switchingFrequency, std::nullopt, numberPointsSampledWaveforms);
    auto voltageHarmonics = calculate_harmonics_data(voltageWaveform.get_time() ? voltageWaveform : sampledVoltageWaveform, switchingFrequency, trimHarmonics, harmonicTrimLossShare, numberPointsSampledWaveforms);
    voltage.set_waveform(sampledVoltageWaveform);
    voltage.set_processed(voltageProcessed);
    voltage.set_harmonics(voltageHarmonics);
    excitation.set_voltage(voltage);
    excitation.set_name(name);
    return excitation;
}

// ---------------------------------------------------------------------------
// Signals and excitations: arithmetic, calculus, volt-seconds, power, records.
// ---------------------------------------------------------------------------

template <class Types>
double Signals<Types>::calculate_waveform_average(const Waveform& waveform, std::optional<double> frequency) {
    // get_time() returns the optional BY VALUE, so indexing it inside the loop copied the whole
    // time axis twice per sample: O(N^2), minutes for an imported waveform with a few hundred
    // thousand points. Take it once.
    const auto time = waveform.get_time().value();
    const auto& data = waveform.get_data();
    if (frequency && Signals<Types>::check_time_axis_spans_one_period(time, frequency.value())) {
        // Open axis (ABT #1713): sample i holds over [t_i, t_i+1), the last one over one more step
        // up to t0 + T. The trapezoid over t_0..t_N-1 left that last step out, divided by (N - 1) dt
        // and ramped every edge: an exactly balanced 688.5 V / -229.5 V rectangle (32 of 128
        // samples high) read a -1.807 V mean, which was then removed from the voltage before
        // integrating it and left a DC on its magnetizing current.
        const double lastStep = time[time.size() - 1] - time[time.size() - 2];
        double voltSeconds = data.back() * lastStep;
        for (size_t i = 0; i + 1 < data.size(); ++i) {
            voltSeconds += data[i] * (time[i + 1] - time[i]);
        }
        return voltSeconds / (time.back() + lastStep - time.front());
    }
    double integration = 0;
    double period = time.back() - time.front();
    for (size_t i = 0; i < data.size() - 1; ++i)
    {
        double area = (data[i + 1] + data[i]) / 2 * (time[i + 1] - time[i]);
        integration += area;
    }
    return integration / period;
}

template <class Types>
auto Signals<Types>::multiply_waveform(Waveform waveform, double scalarValue) -> Waveform {
    auto& data = waveform.get_mutable_data();
    for (auto& datum : data) {
        datum *= scalarValue;
    }
    // A positive factor keeps the shape, so it keeps the label. Zero leaves an identically
    // zero waveform, which is no shape at all: a current scaled to zero kept "rectangular" on
    // 2 vertices and its duty was read from a third that does not exist (ABT #1878). A
    // negative factor flips the shape: a unipolar or flyback waveform is no longer one, and a
    // rectangle's duty becomes 1 - D, not the one its vertices are read for.
    if (!(scalarValue > 0)) {
        waveform.set_ancillary_label(std::nullopt);
    }
    return waveform;
}

template <class Types>
auto Signals<Types>::sum_waveform(Waveform waveform, double scalarValue) -> Waveform {
    auto& data = waveform.get_mutable_data();
    for (auto& datum : data) {
        datum += scalarValue;
    }
    return waveform;
}

template <class Types>
auto Signals<Types>::add_waveforms(Waveform a, const Waveform& b) -> Waveform {
    auto& aData = a.get_mutable_data();
    const auto& bData = b.get_data();
    if (aData.size() != bData.size()) {
        throw std::invalid_argument("add_waveforms: size mismatch (" +
                                    std::to_string(aData.size()) + " vs " +
                                    std::to_string(bData.size()) + ")");
    }
    for (size_t i = 0; i < aData.size(); ++i) {
        aData[i] += bData[i];
    }
    return a;
}

template <class Types>
auto Signals<Types>::subtract_waveforms(Waveform a, const Waveform& b) -> Waveform {
    auto& aData = a.get_mutable_data();
    const auto& bData = b.get_data();
    if (aData.size() != bData.size()) {
        throw std::invalid_argument("subtract_waveforms: size mismatch (" +
                                    std::to_string(aData.size()) + " vs " +
                                    std::to_string(bData.size()) + ")");
    }
    for (size_t i = 0; i < aData.size(); ++i) {
        aData[i] -= bData[i];
    }
    return a;
}

template <class Types>
auto Signals<Types>::shift_waveform(Waveform waveform, int samples) -> Waveform {
    auto& data = waveform.get_mutable_data();
    const int n = static_cast<int>(data.size());
    if (n == 0) {
        throw std::invalid_argument("shift_waveform: empty waveform");
    }
    // Normalize shift into [0, n)
    int s = samples % n;
    if (s < 0) s += n;
    if (s == 0) return waveform;
    std::vector<double> shifted(n);
    for (int i = 0; i < n; ++i) {
        shifted[(i + s) % n] = data[i];
    }
    data = shifted;
    return waveform;
}

template <class Types>
auto Signals<Types>::add_signals(const SignalDescriptor& a, const SignalDescriptor& b, double frequency, const SamplingOptions& options) -> SignalDescriptor {
    if (!a.get_waveform() || !b.get_waveform()) {
        throw std::invalid_argument("add_signals: both signals must have waveforms");
    }
    auto wa = a.get_waveform().value();
    auto wb = b.get_waveform().value();
    auto sa = Helpers::sample(options, wa, frequency);
    auto sb = Helpers::sample(options, wb, frequency);
    auto sum = add_waveforms(sa, sb);
    SignalDescriptor out;
    out.set_waveform(sum);
    out.set_harmonics(Helpers::harmonics_of(options, sum, frequency));
    out.set_processed(Helpers::processed_of(options, out, sum, true));
    return out;
}

template <class Types>
auto Signals<Types>::subtract_signals(const SignalDescriptor& a, const SignalDescriptor& b, double frequency, const SamplingOptions& options) -> SignalDescriptor {
    if (!a.get_waveform() || !b.get_waveform()) {
        throw std::invalid_argument("subtract_signals: both signals must have waveforms");
    }
    auto wa = a.get_waveform().value();
    auto wb = b.get_waveform().value();
    auto sa = Helpers::sample(options, wa, frequency);
    auto sb = Helpers::sample(options, wb, frequency);
    auto diff = subtract_waveforms(sa, sb);
    SignalDescriptor out;
    out.set_waveform(diff);
    out.set_harmonics(Helpers::harmonics_of(options, diff, frequency));
    out.set_processed(Helpers::processed_of(options, out, diff, true));
    return out;
}

template <class Types>
auto Signals<Types>::shift_signal(const SignalDescriptor& s, int samples, double frequency, const SamplingOptions& options) -> SignalDescriptor {
    if (!Types::waveform_ref(s)) {
        throw std::invalid_argument("shift_signal: signal must have a waveform");
    }
    auto sampled = Helpers::sample(options, s.get_waveform().value(), frequency);
    auto shifted = shift_waveform(sampled, samples);
    SignalDescriptor out;
    out.set_waveform(shifted);
    out.set_harmonics(Helpers::harmonics_of(options, shifted, frequency));
    out.set_processed(Helpers::processed_of(options, out, shifted, true));
    return out;
}

template <class Types>
bool Signals<Types>::is_standardized(const SignalDescriptor& signal) {
    if (!Types::waveform_ref(signal)) {
        return false;
    }

    if (signal.get_waveform() && !signal.get_waveform()->get_time()) {
        return false;
    }

    return true;
}

// In case the waveform comes defined with processed data only, we create a MAS format waveform from it, as the rest of
// the code depends on it.
template <class Types>
auto Signals<Types>::standardize_waveform(SignalDescriptor signal, double frequency, const SamplingOptions& options) -> SignalDescriptor {
    // The argument is this function's own copy: it is edited and returned, never copied again, and every presence
    // test reads in place (the MAS getters return copies).
    SignalDescriptor standardized_signal(std::move(signal));
    if (!Types::waveform_ref(standardized_signal)) {
        if (!Types::processed_ref(standardized_signal) && !Types::harmonics_ref(standardized_signal)) {
            Types::fail(ErrorCode::MISSING_DATA, "Signal is not processed");
        }
        if (Types::processed_ref(standardized_signal)) {
            auto waveform = create_waveform(Types::processed_ref(standardized_signal).value(), frequency, options.numberPointsSampledWaveforms);
            standardized_signal.set_waveform(std::move(waveform));
        }
        else {
            auto waveform = reconstruct_signal(Types::harmonics_ref(standardized_signal).value(), frequency, options);
            standardized_signal.set_waveform(std::move(waveform));
        }
    }

    if (Types::waveform_ref(standardized_signal) && !Types::time_ref(*(Types::waveform_ref(standardized_signal)))) {
        auto time = Helpers::linear_spaced_array(0, 1. / Helpers::roundFloat(frequency, 9), Types::waveform_ref(standardized_signal)->get_data().size());
        auto waveform = standardized_signal.get_waveform().value();
        waveform.set_time(std::move(time));
        standardized_signal.set_waveform(std::move(waveform));
    }

    return standardized_signal;
}

template <class Types>
auto Signals<Types>::reconstruct_signal(Harmonics harmonics, double frequency, const SamplingOptions& options) -> Waveform {
    size_t numberPoints = std::max(options.numberPointsSampledWaveforms, 16 * Helpers::round_up_size_to_power_of_2(harmonics.get_frequencies().back() / frequency));
    std::vector<double> data = std::vector<double>(numberPoints, 0);


    for (size_t harmonicIndex = 0; harmonicIndex < harmonics.get_frequencies().size(); ++harmonicIndex) {
        auto amplitude = harmonics.get_amplitudes()[harmonicIndex];
        auto frequencyMultiplier = harmonics.get_frequencies()[harmonicIndex] / frequency;
        // Use numberPoints (not numberPoints-1) to match FFT convention:
        // N samples span [0, T) with step T/N, period boundary is NOT included.
        auto totalAngle = 2 * kWaveformPi / numberPoints * frequencyMultiplier;
        for (size_t i = 0; i < numberPoints; ++i) {
            if (harmonics.get_frequencies()[harmonicIndex] > 0) {
                double angle = i * totalAngle;
                data[i] += sin(angle) * amplitude;
            }
            else {
                data[i] += amplitude;
            }
        }
    }
    // Generate time array matching FFT convention: N samples spanning [0, T)
    // with step T/N, where T = 1/frequency. The period endpoint is NOT included.
    double period = 1. / Helpers::roundFloat(frequency, 9);
    std::vector<double> time(numberPoints);
    for (size_t i = 0; i < numberPoints; ++i) {
        time[i] = i * period / numberPoints;
    }
    Waveform waveform;
    waveform.set_data(data);
    waveform.set_time(time);
    return waveform;
}

template <class Types>
void Signals<Types>::throw_if_processed_cannot_define_waveform(const ProcessedWaveform& processed, const std::string& what) {
    auto label = processed.get_label();
    std::string labelName(Helpers::label_enumerator(label));
    if (label == WaveformLabel::CUSTOM || label == WaveformLabel::RECTANGULAR_DCM) {
        Types::fail(ErrorCode::MISSING_DATA,
            "The " + what + " has no waveform and its processed label " + labelName +
            " has no parametric form to build one from: supply the sampled waveform");
    }
    std::vector<std::string> missing;
    if (!processed.get_peak_to_peak()) {
        missing.push_back("peakToPeak");
    }
    if (label != WaveformLabel::SINUSOIDAL && !processed.get_duty_cycle()) {
        missing.push_back("dutyCycle");
    }
    const bool withDeadTime = label == WaveformLabel::TRIANGULAR_WITH_DEADTIME ||
                              label == WaveformLabel::RECTANGULAR_WITH_DEADTIME ||
                              label == WaveformLabel::SECONDARY_RECTANGULAR_WITH_DEADTIME ||
                              label == WaveformLabel::FLYBACK_SECONDARY_WITH_DEADTIME;
    if (withDeadTime && !processed.get_dead_time()) {
        missing.push_back("deadTime");
    }
    if (!missing.empty()) {
        std::string fields;
        for (auto& field : missing) {
            fields += (fields.empty() ? "" : ", ") + field;
        }
        Types::fail(ErrorCode::MISSING_DATA,
            "The " + what + " has no waveform, and its processed data cannot define a " + labelName +
            " one: missing " + fields);
    }
}

template <class Types>
double Signals<Types>::calculate_max_volt_seconds(const OperatingPointExcitation& excitation) {
    if (!Types::voltage_ref(excitation)) {
        return 0.0;
    }
    // MAS::OperatingPointExcitation::get_voltage() (and every other MAS-
    // generated optional getter on this path) returns
    // `std::optional<...>` BY VALUE (MAS.hpp:4650). Binding
    //     const auto& voltage = excitation.get_voltage().value();
    // takes a reference to the contents of the temporary optional, which
    // dies at the end of the full-expression — leaving `voltage` dangling
    // and silently returning an empty optional from
    // `voltage.get_waveform()` even when the original excitation has a
    // populated voltage waveform. Symptom upstream was the transformer
    // saturation-aware initial-N (CoreAdviserDataset.cpp:552) computing
    // `nFromSat = 0`, falling back to 5 turns, and then the saturation
    // filter rejecting every ferrite core for PSFB / SRC / LLC / Vienna
    // designs because B_peak = V·s / (N·Ae) ≫ B_sat at N=5.
    // Copy each level by value so all references stay valid for the
    // whole function.
    const auto voltage = excitation.get_voltage().value();
    const auto waveformOpt = voltage.get_waveform();
    if (waveformOpt.has_value() && waveformOpt.value().get_time().has_value()) {
        const auto& wf = waveformOpt.value();
        const auto& data = wf.get_data();
        const auto timeOpt = wf.get_time();
        const auto& time = timeOpt.value();
        const size_t n = std::min(data.size(), time.size());
        if (n < 2) return 0.0;

        // Limit integration to at most ONE switching period. Multi-cycle
        // waveforms (typically ngspice transient output) with a small
        // numerical DC bias on V accumulate spurious drift in the running
        // integral; one period is the relevant span regardless of how many
        // periods the caller supplied.
        //
        // If frequency is unknown (legacy path), fall back to integrating
        // the whole waveform — the historical behaviour.
        const double frequency = excitation.get_frequency();
        const double tStart = time.front();
        const double tEnd = (frequency > 0.0)
                                ? tStart + 1.0 / frequency
                                : time.back() + 1.0;  // never reached
        size_t lastSample = 0;
        double voltSecondsOverSpan = 0.0;
        for (size_t j = 0; j + 1 < n; ++j) {
            if (time[j] >= tEnd) break;
            voltSecondsOverSpan += data[j] * (time[j + 1] - time[j]);
            lastSample = j + 1;
        }
        const double span = time[lastSample] - tStart;
        if (span <= 0.0) return 0.0;
        // The flux linkage lambda(t) = int (V - <V>) dt swings symmetrically about its
        // mean; its PEAK (what B_peak = lambda_pk / (N * A_e) needs) is half its
        // peak-to-peak. max|int_0^t V dt| is the whole excursion for a waveform that
        // starts at its flux minimum (a sine starting at 0 V, a square starting at an
        // edge) — 2x the peak — and depends on where the sampling starts. The DC part
        // <V> is removed: a winding cannot hold a steady voltage, so a non-zero mean
        // (numerical bias, rounding) is a ramp, not a flux excursion. This is the same
        // quantity the sinusoidal fallback below returns (V_peak / omega).
        const double meanVoltage = voltSecondsOverSpan / span;
        double integral = 0.0;
        double minimumIntegral = 0.0;
        double maximumIntegral = 0.0;
        for (size_t j = 0; j < lastSample; ++j) {
            integral += (data[j] - meanVoltage) * (time[j + 1] - time[j]);
            minimumIntegral = std::min(minimumIntegral, integral);
            maximumIntegral = std::max(maximumIntegral, integral);
        }
        return (maximumIntegral - minimumIntegral) / 2.0;
    }
    // Sinusoidal fallback from processed peak: V·t_max = V_peak / ω.
    const auto processedOpt = voltage.get_processed();
    if (processedOpt.has_value() && processedOpt.value().get_peak().has_value()) {
        // DOCUMENTED DEFAULT: with no usable frequency this rough estimator
        // assumes 100 kHz (typical SMPS); the result is only a sizing heuristic
        // and callers needing exactness must provide the frequency.
        double frequency = excitation.get_frequency() > 0 ? excitation.get_frequency() : 100000.0;
        double omega = 2.0 * kWaveformPi * frequency;
        if (omega > 0) {
            return processedOpt.value().get_peak().value() / omega;
        }
    }
    return 0.0;
}

template <class Types>
auto Signals<Types>::calculate_derivative_waveform(Waveform waveform, const SamplingOptions& options) -> Waveform {
    std::vector<double> sourceData = waveform.get_data();
    std::vector<double> sourceTime = waveform.get_time().value();

    std::vector<double> tempData = sourceData;
    std::vector<double> tempTime = sourceTime;


    std::vector<double> derivative;
    std::vector<double> derivativeTime;
    std::vector<double> data;
    Waveform derivativeWaveform;
    SignalDescriptor voltageSignalDescriptor;
    auto originalTime = tempTime;

    if (is_waveform_sampled(waveform, options.numberPointsSampledWaveforms)) {
        tempData.push_back(tempData[0]);
        double difference = tempTime[tempTime.size() - 1] - tempTime[tempTime.size() - 2];
        tempTime.push_back(tempTime[tempTime.size() - 1] + difference);
    }
    else {
        // FIXED: BUG-04 — Use period-based wrapping
        double wrapPeriod = tempTime.back() - tempTime.front();
        tempData.push_back(tempData[0]);
        tempTime.push_back(tempTime[tempTime.size() - 1] + wrapPeriod);
    }

    std::adjacent_difference(tempData.begin(), tempData.end(), tempData.begin());
    derivative = std::vector<double>(tempData.begin() + 1, tempData.end());

    std::adjacent_difference(tempTime.begin(), tempTime.end(), tempTime.begin());
    derivativeTime = std::vector<double>(tempTime.begin() + 1, tempTime.end());

    if (is_waveform_sampled(waveform, options.numberPointsSampledWaveforms)) {
        for (size_t i = 0; i < derivative.size(); ++i) {
            data.push_back(derivative[i] / derivativeTime[i]);
        }
        derivativeWaveform.set_time(originalTime);
    }
    else {
        std::vector<double> finalTime;
        for (size_t i = 0; i < derivative.size() - 1; ++i) {
            if (derivativeTime[i] == 0) {
                continue;
            }
            data.push_back(derivative[i] / derivativeTime[i]);
            data.push_back(derivative[i] / derivativeTime[i]);
            finalTime.push_back(originalTime[i]);
            finalTime.push_back(originalTime[i + 1]);
        }
        if (derivativeTime[derivative.size() - 1] != 0) {
            finalTime.insert(finalTime.begin(), finalTime[0]);
            data.insert(data.begin(), data[data.size() - 1]);
        }
        derivativeWaveform.set_time(finalTime);
    }

    derivativeWaveform.set_data(data);
    return derivativeWaveform;
}

template <class Types>
auto Signals<Types>::calculate_integral_waveform(Waveform waveform, bool subtractAverage) -> Waveform {
    std::vector<double> data = waveform.get_data();
    std::vector<double> time = waveform.get_time().value();
    std::vector<double> integration;
    Waveform resultWaveform(waveform);
    // The integral is a different shape from its integrand: a rectangular voltage integrates
    // to a triangular magnetizing current. Copying the voltage's label onto it made a 3- or
    // 4-vertex triangle "rectangular" or "bipolarRectangular", whose offset and duty were then
    // read at vertex indices it does not have (ABT #1878). The integral's shape is the one its
    // data shows, so it carries no label.
    resultWaveform.set_ancillary_label(std::nullopt);

    // FIXED: BUG-02 — Ensure integration result matches time vector size
    double integral = 0;
    size_t integrationSize = std::min(data.size(), time.size());
    integration.push_back(integral);
    for (size_t i = 0; i < integrationSize - 1; ++i) {
        double timePerPoint = time[i + 1] - time[i];
        integral += data[i] * timePerPoint;
        integration.push_back(integral);
    }
    resultWaveform.set_data(integration);

    if (subtractAverage) {
        // The integration constant is the integral's average over the whole PERIOD (ABT #1713).
        // Sample i holds data[i] over [t_i, t_i+1); the last sample holds over one more step,
        // [t_N-1, t_N-1 + dt), which closes the period of a sampled waveform (N points spanning
        // [0, T)). The trapezoid of the integral over t_0..t_N-1 alone left that interval out and
        // divided by (N - 1) dt: a zero-volt-second voltage kept ~1 % of its peak as DC.
        if (integrationSize < 2) {
            Types::fail(ErrorCode::INVALID_INPUT, "calculate_integral_waveform: the waveform needs at least 2 samples to remove the integration constant");
        }
        double lastStep = time[integrationSize - 1] - time[integrationSize - 2];
        if (!(lastStep > 0)) {
            Types::fail(ErrorCode::INVALID_INPUT, "calculate_integral_waveform: the last two samples share an instant, so the hold of the last sample (and the period) is undefined");
        }
        double closedIntegral = integration.back() + data[integrationSize - 1] * lastStep;
        double area = 0;
        for (size_t i = 0; i + 1 < integration.size(); ++i) {
            area += (integration[i] + integration[i + 1]) / 2 * (time[i + 1] - time[i]);
        }
        area += (integration.back() + closedIntegral) / 2 * lastStep;
        double period = time[integrationSize - 1] + lastStep - time[0];
        resultWaveform = sum_waveform(resultWaveform, -area / period);
    }

    // Taken once: get_time() copies the whole axis on every call (see calculate_waveform_average).
    const auto resultTime = resultWaveform.get_time().value();
    const auto& resultData = resultWaveform.get_data();
    std::vector<double> distinctData;
    std::vector<double> distinctTime;
    for (size_t i = 0; i < resultData.size(); ++i){
        if (distinctData.size() != 0) {
            if (resultData[i] == distinctData.back() && resultTime[i] == distinctTime.back())
                continue;
        }

        distinctData.push_back(resultData[i]);
        distinctTime.push_back(resultTime[i]);
    }

    resultWaveform.set_data(distinctData);
    resultWaveform.set_time(distinctTime);

    return resultWaveform;
}

template <class Types>
auto Signals<Types>::add_offset_to_excitation(SignalDescriptor signalDescriptor, double offset, double frequency, const SamplingOptions& options) -> SignalDescriptor {
    auto waveform = signalDescriptor.get_waveform().value();
    std::vector<double> source = waveform.get_data();
    std::vector<double> modified_data;

    for (auto& elem : source) {
        modified_data.push_back(elem + offset);
    }

    waveform.set_data(modified_data);
    signalDescriptor.set_waveform(waveform);
    auto sampledWaveform = Helpers::sample(options, waveform, frequency);
    signalDescriptor.set_harmonics(Helpers::harmonics_of(options, waveform, sampledWaveform, frequency));
    signalDescriptor.set_processed(Helpers::processed_of(options, signalDescriptor, sampledWaveform, true, signalDescriptor.get_processed()));
    return signalDescriptor;
}

template <class Types>
auto Signals<Types>::get_excitation_with_proportional_current(OperatingPointExcitation excitation, double proportion, const SamplingOptions& options) -> OperatingPointExcitation {
    if (!Types::current_ref(excitation)) {
        Types::fail(ErrorCode::MISSING_DATA, "Excitation is missing current");
    }
    if (!excitation.get_current()->get_waveform()) {
        Types::fail(ErrorCode::MISSING_DATA, "Current is missing waveform");
    }
    auto current = excitation.get_current().value();
    auto multipliedWaveform = multiply_waveform(current.get_waveform().value(), proportion);
    current.set_waveform(multipliedWaveform);
    auto sampledCurrentWaveform = Helpers::sample(options, multipliedWaveform, excitation.get_frequency());
    current.set_harmonics(Helpers::harmonics_of(options, multipliedWaveform, sampledCurrentWaveform, excitation.get_frequency()));
    // The basic processed data (peak, peak to peak, offset) scale with the waveform, so they are calculated again:
    // handing over the previous processed data would keep its values. Only the label survives, as the shape does,
    // which is only for a positive proportion (see multiply_waveform).
    auto previousProcessedCurrent = current.get_processed();
    auto processedCurrent = Helpers::processed_of(options, current, sampledCurrentWaveform, true, std::nullopt);
    if (previousProcessedCurrent && proportion > 0) {
        processedCurrent.set_label(previousProcessedCurrent->get_label());
    }
    current.set_processed(processedCurrent);

    excitation.set_current(current);
    return excitation;
}

template <class Types>
auto Signals<Types>::get_excitation_with_proportional_voltage(OperatingPointExcitation excitation, double proportion, const SamplingOptions& options) -> OperatingPointExcitation {
    if (!Types::voltage_ref(excitation)) {
        Types::fail(ErrorCode::MISSING_DATA, "Excitation is missing voltage");
    }
    if (!excitation.get_voltage()->get_waveform()) {
        Types::fail(ErrorCode::MISSING_DATA, "voltage is missing waveform");
    }
    auto voltage = excitation.get_voltage().value();
    auto multipliedWaveform = multiply_waveform(voltage.get_waveform().value(), proportion);
    voltage.set_waveform(multipliedWaveform);
    auto sampledVoltageWaveform = Helpers::sample(options, multipliedWaveform, excitation.get_frequency());
    voltage.set_harmonics(Helpers::harmonics_of(options, multipliedWaveform, sampledVoltageWaveform, excitation.get_frequency()));
    // The basic processed data (peak, peak to peak, offset) scale with the waveform, so they are calculated again:
    // handing over the previous processed data would keep its values. Only the label survives, as the shape does,
    // which is only for a positive proportion (see multiply_waveform).
    auto previousProcessedVoltage = voltage.get_processed();
    auto processedVoltage = Helpers::processed_of(options, voltage, sampledVoltageWaveform, true, std::nullopt);
    if (previousProcessedVoltage && proportion > 0) {
        processedVoltage.set_label(previousProcessedVoltage->get_label());
    }
    voltage.set_processed(processedVoltage);
    excitation.set_voltage(voltage);
    return excitation;
}

template <class Types>
auto Signals<Types>::prune_harmonics(OperatingPointExcitation excitation, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex) -> OperatingPointExcitation {
    if (Types::current_ref(excitation)) {
        excitation.set_current(prune_harmonics(excitation.get_current().value(), windingLossesHarmonicAmplitudeThreshold, mainHarmonicIndex));
    }
    if (Types::voltage_ref(excitation)) {
        excitation.set_voltage(prune_harmonics(excitation.get_voltage().value(), windingLossesHarmonicAmplitudeThreshold, mainHarmonicIndex));
    }
    if (Types::magnetizing_current_ref(excitation)) {
        excitation.set_magnetizing_current(prune_harmonics(excitation.get_magnetizing_current().value(), windingLossesHarmonicAmplitudeThreshold, mainHarmonicIndex));
    }

    return excitation;
}

template <class Types>
auto Signals<Types>::prune_harmonics(SignalDescriptor signalDescriptor, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex) -> SignalDescriptor {
    if (!Types::harmonics_ref(signalDescriptor)) {
        Types::fail(ErrorCode::MISSING_DATA, "Signal has no harmonics to prune");
    }
    auto unprunedHarmonics = signalDescriptor.get_harmonics().value();
    Harmonics prunedHarmonics;
    auto harmonicsIndexesToMaintain = Helpers::get_main_harmonic_indexes(unprunedHarmonics, windingLossesHarmonicAmplitudeThreshold, mainHarmonicIndex);
    prunedHarmonics.get_mutable_amplitudes().push_back(unprunedHarmonics.get_amplitudes()[0]);
    prunedHarmonics.get_mutable_frequencies().push_back(unprunedHarmonics.get_frequencies()[0]);

    for (auto harmonicIndex : harmonicsIndexesToMaintain) {
        prunedHarmonics.get_mutable_amplitudes().push_back(unprunedHarmonics.get_amplitudes()[harmonicIndex]);
        prunedHarmonics.get_mutable_frequencies().push_back(unprunedHarmonics.get_frequencies()[harmonicIndex]);
    }

    signalDescriptor.set_harmonics(prunedHarmonics);

    return signalDescriptor;    
}

template <class Types>
auto Signals<Types>::calculate_volt_second_balance(const Waveform& voltageSampledWaveform, const std::string& context, std::optional<double> voltageScale) -> VoltSecondBalance {
    // ABT #1585: the magnetizing current is the integral of the voltage over the inductance. Only
    // the integration constant is removed (calculate_integral_waveform), so a voltage whose
    // volt-seconds do not balance over the period ramps the "current" by its imbalance instead of
    // describing the flux swing: Kirchhoff's line-cycle PFC inductor voltages gave 1635 A against
    // 12.3 A of real winding current, and every core then failed the energy-stored gate.
    if (!voltageSampledWaveform.get_time() || voltageSampledWaveform.get_data().size() < 2) {
        Types::fail(ErrorCode::MISSING_DATA,
            context + ": the voltage needs a sampled waveform with a time axis to check its volt-second balance");
    }
    if (voltageScale && (!std::isfinite(voltageScale.value()) || voltageScale.value() < 0)) {
        Types::fail(ErrorCode::INVALID_INPUT, context + ": the scale a voltage's volt-second balance is judged against must be "
                                    "a finite value >= 0, not " + fourier::format_quantity(voltageScale.value(), "V"));
    }
    const auto& data = voltageSampledWaveform.get_data();
    double peakMagnitude = 0;
    for (double value : data) {
        peakMagnitude = std::max(peakMagnitude, std::fabs(value));
    }
    const double scale = voltageScale ? voltageScale.value() : peakMagnitude;
    VoltSecondBalance balance;
    balance.meanVoltage = calculate_waveform_average(voltageSampledWaveform);
    const auto time = voltageSampledWaveform.get_time().value();
    balance.period = time.back() - time.front();
    balance.netVoltSeconds = balance.meanVoltage * balance.period;
    auto acFluxLinkage = calculate_integral_waveform(sum_waveform(voltageSampledWaveform, -balance.meanVoltage), true);
    const auto& acData = acFluxLinkage.get_data();
    balance.acSwing = *std::max_element(acData.begin(), acData.end()) - *std::min_element(acData.begin(), acData.end());
    // ABT #2112: a swing within rounding of the voltage's scale is no swing (negligibleVoltSecondFraction).
    if (balance.acSwing <= negligibleVoltSecondFraction * scale * balance.period) {
        balance.acSwing = 0;
    }
    if (balance.acSwing > 0) {
        balance.imbalance = std::fabs(balance.netVoltSeconds) / balance.acSwing;
    }
    else {
        // A constant voltage: any non-negligible value is pure imbalance; a negligible one is no voltage at all.
        balance.imbalance = std::fabs(balance.meanVoltage) > negligibleVoltSecondFraction * scale ? std::numeric_limits<double>::infinity() : 0;
    }
    return balance;
}

template <class Types>
std::optional<std::string> Signals<Types>::describe_volt_second_imbalance(const Waveform& voltageSampledWaveform, const std::string& context) {
    return describe_volt_second_imbalance(calculate_volt_second_balance(voltageSampledWaveform, context), context);
}

template <class Types>
std::optional<std::string> Signals<Types>::describe_volt_second_imbalance(const VoltSecondBalance& balance, const std::string& context) {
    if (balance.acSwing <= 0) {
        // ABT #2112: no swing, so no ratio: the imbalance is the constant itself.
        if (balance.imbalance > 0) {
            return context + ": the voltage is a constant " + fourier::format_quantity(balance.meanVoltage, "V") + ", which drifts the flux linkage by " +
                fourier::format_quantity(balance.netVoltSeconds, "V*s") + " every " + fourier::format_quantity(balance.period, "s") +
                " period. A constant voltage has no periodic steady state, so its integral is not a magnetizing current";
        }
        return std::nullopt;
    }
    if (balance.imbalance > maximumVoltSecondImbalance) {
        return context + ": the voltage is not volt-second balanced: its mean of " + fourier::format_quantity(balance.meanVoltage, "V") +
            " drifts the flux linkage by " + fourier::format_quantity(balance.netVoltSeconds, "V*s") + " every " +
            fourier::format_quantity(balance.period, "s") + " period, " + fourier::format_significant(balance.imbalance, 2) +
            " times its AC swing of " + fourier::format_quantity(balance.acSwing, "V*s") + " (the limit is " +
            fourier::format_significant(maximumVoltSecondImbalance, 2) + "). In steady state a winding's voltage averages to zero over "
            "a period: give a balanced steady-state voltage, or the magnetizing current itself";
    }
    return std::nullopt;
}

template <class Types>
void Signals<Types>::check_volt_second_balance(const Waveform& voltageSampledWaveform, const std::string& context) {
    auto imbalance = describe_volt_second_imbalance(voltageSampledWaveform, context);
    if (imbalance) {
        Types::fail(ErrorCode::INVALID_INPUT, imbalance.value());
    }
}

template <class Types>
auto Signals<Types>::remove_resistive_drop(const OperatingPointExcitation& excitation, double dcResistance, const SamplingOptions& options) -> OperatingPointExcitation {
    std::string name = "Excitation '" + excitation.get_name().value_or("unnamed") + "'";
    if (!std::isfinite(dcResistance) || dcResistance < 0) {
        Types::fail(ErrorCode::INVALID_INPUT, name + ": a winding's DC resistance must be a finite value >= 0, not " +
                                    fourier::format_quantity(dcResistance, "Ohm"));
    }
    if (!Types::voltage_ref(excitation)) {
        Types::fail(ErrorCode::MISSING_DATA, name + ": no voltage to remove the resistive drop from");
    }
    if (!Types::current_ref(excitation)) {
        Types::fail(ErrorCode::MISSING_DATA, name + ": no current, so its resistive drop is not known");
    }
    double frequency = excitation.get_frequency();
    if (!(frequency > 0)) {
        Types::fail(ErrorCode::INVALID_INPUT, name + ": the frequency must be positive to read its current periodically");
    }
    double period = 1.0 / frequency;
    auto voltage = standardize_waveform(excitation.get_voltage().value(), frequency, options).get_waveform().value();
    auto current = standardize_waveform(excitation.get_current().value(), frequency, options).get_waveform().value();
    const auto voltageTime = voltage.get_time().value();
    const auto& voltageData = voltage.get_data();
    const auto currentTime = current.get_time().value();
    const auto& currentData = current.get_data();
    if (voltageTime.size() < 2 || currentTime.size() < 2 || voltageTime.size() != voltageData.size() || currentTime.size() != currentData.size()) {
        Types::fail(ErrorCode::INVALID_INPUT, name + ": the voltage and the current need at least two points with one time each");
    }
    double tolerance = period * 1e-9;
    if (currentTime.back() - currentTime.front() > period + tolerance * 1e3) {
        Types::fail(ErrorCode::INVALID_INPUT, name + ": the current spans " + fourier::format_quantity(currentTime.back() - currentTime.front(), "s") +
                                    ", more than one period (" + fourier::format_quantity(period, "s") + "), so it cannot be read periodically");
    }

    // The voltage must be given over one period, on a closed axis [t0, t0 + T] or on an open sampled one
    // [t0, t0 + T - dt] (Signals<Types>::check_time_axis_spans_one_period, which throws otherwise). Both
    // are read periodically, an open axis running linearly from its last sample back to its first one at
    // t0 + T, as the sampler reads it. The corrected voltage keeps the voltage's own axis when it can: a
    // sampled voltage whose current has no knot and no edge off its samples (both sampled on one grid)
    // stays the same sampled waveform, so it is sampled to the same number of points as the voltage it
    // replaces. Otherwise it is given on the closed axis [t0, t0 + T], with the knots of both waveforms.
    const bool openVoltageAxis = Signals<Types>::check_time_axis_spans_one_period(voltageTime, frequency);
    const double periodStart = voltageTime.front();
    const double periodEnd = periodStart + period;
    std::vector<double> instants;
    for (double instant : voltageTime) {
        // A closed axis ends at t0 + T within the period check's tolerance: that end is periodEnd.
        if (instant < periodEnd - tolerance) {
            instants.push_back(instant);
        }
    }
    const size_t numberVoltageKnots = instants.size();
    for (double instant : currentTime) {
        double shift = std::fmod(instant - periodStart, period);
        if (shift < 0) {
            shift += period;
        }
        if (period - shift > tolerance) {
            instants.push_back(periodStart + shift);
        }
    }
    std::sort(instants.begin(), instants.end());
    std::vector<double> uniqueInstants;
    for (double instant : instants) {
        if (uniqueInstants.empty() || instant - uniqueInstants.back() > tolerance) {
            uniqueInstants.push_back(instant);
        }
    }
    // Instants within tolerance of t0 + T are that period end, which the closed axis adds below.
    if (periodEnd - uniqueInstants.back() <= tolerance) {
        uniqueInstants.pop_back();
    }

    std::vector<std::pair<double, double>> limits;
    double voltagePeak = 0;
    for (double value : voltageData) {
        voltagePeak = std::max(voltagePeak, std::fabs(value));
    }
    bool singleValued = true;
    for (double instant : uniqueInstants) {
        auto [voltageLeft, voltageRight] = Helpers::periodic_waveform_limits_at(voltageTime, voltageData, instant, period, tolerance);
        auto [currentLeft, currentRight] = Helpers::periodic_waveform_limits_at(currentTime, currentData, instant, period, tolerance);
        double left = voltageLeft - dcResistance * currentLeft;
        double right = voltageRight - dcResistance * currentRight;
        limits.emplace_back(left, right);
        if (std::fabs(right - left) > 1e-12 * std::max({voltagePeak, std::fabs(left), std::fabs(right)})) {
            singleValued = false;
        }
    }

    std::vector<double> time;
    std::vector<double> data;
    if (openVoltageAxis && uniqueInstants.size() == numberVoltageKnots && singleValued) {
        // The voltage's own sampled axis, one value per sample.
        for (size_t index = 0; index < uniqueInstants.size(); ++index) {
            time.push_back(voltageTime[index]);
            data.push_back(limits[index].second);
        }
    }
    else {
        // The closed axis [t0, t0 + T]: the first knot starts the period, t0 + T ends it with the left
        // limit at the period boundary, and every edge inside keeps its value on both sides.
        for (size_t index = 0; index < uniqueInstants.size(); ++index) {
            auto [left, right] = limits[index];
            if (index > 0) {
                time.push_back(uniqueInstants[index]);
                data.push_back(left);
            }
            if (index == 0 || right != left) {
                time.push_back(uniqueInstants[index]);
                data.push_back(right);
            }
        }
        time.push_back(periodEnd);
        data.push_back(limits[0].first);
    }

    Waveform magnetizingVoltageWaveform;
    magnetizingVoltageWaveform.set_time(time);
    magnetizingVoltageWaveform.set_data(data);
    SignalDescriptor magnetizingVoltage;
    magnetizingVoltage.set_waveform(magnetizingVoltageWaveform);
    OperatingPointExcitation result = excitation;
    result.set_voltage(magnetizingVoltage);
    return result;
}

template <class Types>
double Signals<Types>::calculate_instantaneous_power(OperatingPointExcitation excitation, const SamplingOptions& options) {
    double frequency = excitation.get_frequency();
    if (!Types::voltage_ref(excitation)) {
        Types::fail(ErrorCode::MISSING_DATA, "Voltage signal is missing");
    }
    if (!excitation.get_voltage()->get_waveform()) {
        Types::fail(ErrorCode::MISSING_DATA, "Voltage waveform is missing");
    }
    if (!Types::current_ref(excitation)) {
        Types::fail(ErrorCode::MISSING_DATA, "Current signal is missing");
    }
    if (!excitation.get_current()->get_waveform()) {
        Types::fail(ErrorCode::MISSING_DATA, "Current waveform is missing");
    }
    Waveform voltageSampledWaveform = excitation.get_voltage()->get_waveform().value();
    Waveform currentSampledWaveform = excitation.get_current()->get_waveform().value();

    // Both signals go on one grid, as fine as the finer of them, and |v*i| is averaged over ALL of
    // it. The loop used to stop at the 128-sample setting while the sampler keeps a denser
    // waveform's own resolution, so an imported waveform (8192 samples) was averaged over the
    // first 1.6 % of its period and the figure moved with the file's resolution (ABT #1325).
    size_t numberPoints = options.numberPointsSampledWaveforms;
    for (const auto* waveform : {&voltageSampledWaveform, &currentSampledWaveform}) {
        size_t size = waveform->get_data().size();
        if (size > numberPoints) {
            // Exact powers of 2 are kept as they are: the rounding goes through a floating log.
            numberPoints = (size & (size - 1)) == 0? size : Helpers::round_up_size_to_power_of_2(size);
        }
    }
    if (voltageSampledWaveform.get_data().size() != numberPoints) {
        voltageSampledWaveform = Helpers::sample(options, voltageSampledWaveform, frequency, numberPoints);
    }
    if (currentSampledWaveform.get_data().size() != numberPoints) {
        currentSampledWaveform = Helpers::sample(options, currentSampledWaveform, frequency, numberPoints);
    }
    if (voltageSampledWaveform.get_data().size() != currentSampledWaveform.get_data().size()) {
        Types::fail(ErrorCode::INVALID_INPUT,
            "calculate_instantaneous_power: voltage and current sampled to " +
            std::to_string(voltageSampledWaveform.get_data().size()) + " and " +
            std::to_string(currentSampledWaveform.get_data().size()) + " points; they must share one grid");
    }

    std::vector<double> powerPoints;

    for (size_t i = 0; i < voltageSampledWaveform.get_data().size(); i++) {
        powerPoints.push_back(fabs(voltageSampledWaveform.get_data()[i] * currentSampledWaveform.get_data()[i]));
    }

    double instantaneousPower = std::accumulate(std::begin(powerPoints), std::end(powerPoints), 0.0) /
                             powerPoints.size();
    return instantaneousPower;
}

template <class Types>
void Signals<Types>::scale_time_to_frequency(OperatingPointExcitation& excitation, double newFrequency, bool cleanFrequencyDependentFields, bool processSignals, bool useCurrentAsBase, const SamplingOptions& options) {
    excitation.set_frequency(newFrequency);
    // A signal whose time axis is rescaled keeps its waveform; its harmonics and processed data were
    // derived from the old time axis. They are recomputed from the rescaled waveform when processSignals
    // is set, and dropped otherwise, so that no consumer reads a spectrum at the old frequencies (a
    // swept DMC record kept its 100 kHz ripple harmonic while its waveform moved to 1 MHz, ABT #1764).
    // A signal without a waveform is described by its processed data alone and is left as it is.
    auto rescale = [&](SignalDescriptor signal) {
        signal.set_waveform(scale_time_to_frequency(signal.get_waveform().value(), newFrequency));
        if (processSignals) {
            auto sampledWaveform = Helpers::sample(options, signal.get_waveform().value(), newFrequency);
            signal.set_harmonics(Helpers::harmonics_of(options, signal.get_waveform().value(), sampledWaveform, newFrequency));
            signal.set_processed(Helpers::processed_of(options, signal, sampledWaveform, true));
        }
        else {
            signal.set_harmonics(std::nullopt);
            signal.set_processed(std::nullopt);
        }
        return signal;
    };
    if (excitation.get_current() && excitation.get_current()->get_waveform()) {
        excitation.set_current(rescale(excitation.get_current().value()));
    }
    if (excitation.get_voltage() && excitation.get_voltage()->get_waveform()) {
        excitation.set_voltage(rescale(excitation.get_voltage().value()));
    }
    if (cleanFrequencyDependentFields) {
        if (useCurrentAsBase) {
            excitation.set_voltage(std::nullopt);
        }
        else {
            excitation.set_current(std::nullopt);
        }
        excitation.set_magnetizing_current(std::nullopt);
        excitation.set_magnetic_flux_density(std::nullopt);
        excitation.set_magnetic_field_strength(std::nullopt);
    }
    else {
        if (excitation.get_magnetizing_current() && excitation.get_magnetizing_current()->get_waveform()) {
            excitation.set_magnetizing_current(rescale(excitation.get_magnetizing_current().value()));
        }
        if (excitation.get_magnetic_flux_density() && excitation.get_magnetic_flux_density()->get_waveform()) {
            excitation.set_magnetic_flux_density(rescale(excitation.get_magnetic_flux_density().value()));
        }
        if (excitation.get_magnetic_field_strength() && excitation.get_magnetic_field_strength()->get_waveform()) {
            excitation.set_magnetic_field_strength(rescale(excitation.get_magnetic_field_strength().value()));
        }
    }
}

template <class Types>
auto Signals<Types>::scale_time_to_frequency(Waveform waveform, double newFrequency) -> Waveform {
    std::vector<double> scaledTime;
    std::vector<double> time = waveform.get_time().value();
    double oldFrequency = 1.0 / (time.back() - time.front());
    for (auto& timePoint : time) {
        scaledTime.push_back(timePoint * oldFrequency / newFrequency);
    }
    waveform.set_time(scaledTime);
    return waveform;
}

// Valleys of a record, found with a hysteresis of `noise`: a reversal smaller than that is not a
// flux reversal. Plateaus keep their first sample.
template <class Types>
std::vector<size_t> Signals<Types>::find_valleys(const std::vector<double>& data, double noise) {
    std::vector<size_t> valleys;
    int direction = 0;  // +1 rising towards a peak, -1 falling towards a valley, 0 not yet known
    size_t extremum = 0;
    for (size_t i = 1; i < data.size(); ++i) {
        if (direction == 0) {
            if (data[i] > data[0] + noise) {
                direction = 1;
                extremum = i;
            }
            else if (data[i] < data[0] - noise) {
                direction = -1;
                extremum = i;
            }
        }
        else if (direction > 0) {
            if (data[i] > data[extremum]) {
                extremum = i;
            }
            else if (data[extremum] - data[i] > noise) {
                direction = -1;
                extremum = i;
            }
        }
        else {
            if (data[i] < data[extremum]) {
                extremum = i;
            }
            else if (data[i] - data[extremum] > noise) {
                valleys.push_back(extremum);
                direction = 1;
                extremum = i;
            }
        }
    }
    return valleys;
}

template <class Types>
std::optional<std::vector<size_t>> Signals<Types>::find_switching_cycle_valleys(const std::vector<double>& time, const std::vector<double>& data) {
    if (data.size() != time.size()) {
        Types::fail(ErrorCode::INVALID_INPUT,
            "Switching cycles: the record has " + std::to_string(data.size()) + " samples and " + std::to_string(time.size()) + " time points");
    }
    if (data.size() < 2 * minimumSwitchingCyclesInRecord + 1) {
        return std::nullopt;  // too few samples to hold that many cycles
    }
    auto [minimumIt, maximumIt] = std::minmax_element(data.begin(), data.end());
    double recordPeakToPeak = *maximumIt - *minimumIt;
    if (!(recordPeakToPeak > 0)) {
        return std::nullopt;
    }
    // A reversal below one part in 1e9 of the record's swing is the round-off of the waveform's
    // arithmetic (resampling, scaling current into flux), not a reversal.
    auto valleys = find_valleys(data, recordPeakToPeak * 1e-9);
    if (valleys.size() < minimumSwitchingCyclesInRecord + 1) {
        return std::nullopt;
    }
    double recordDuration = time.back() - time.front();
    for (size_t cycleIndex = 0; cycleIndex + 1 < valleys.size(); ++cycleIndex) {
        double duration = time[valleys[cycleIndex + 1]] - time[valleys[cycleIndex]];
        if (duration * static_cast<double>(minimumSwitchingCyclesInRecord) > recordDuration) {
            return std::nullopt;
        }
    }
    return valleys;
}

template <class Types>
std::vector<size_t> Signals<Types>::regularize_switching_cycle_valleys(const std::vector<double>& time, const std::vector<double>& data, std::vector<size_t> valleys) {
    if (data.size() != time.size() || valleys.size() < 3 || valleys.back() >= data.size()) {
        Types::fail(ErrorCode::INVALID_INPUT,
            "Switching cycles: the record has " + std::to_string(data.size()) + " samples, " + std::to_string(time.size()) +
            " time points and " + std::to_string(valleys.size()) + " valleys; at least 3 valleys inside the record are needed");
    }
    const size_t numberCycles = valleys.size() - 1;
    std::vector<double> durations(numberCycles);
    for (size_t cycleIndex = 0; cycleIndex < numberCycles; ++cycleIndex) {
        durations[cycleIndex] = time[valleys[cycleIndex + 1]] - time[valleys[cycleIndex]];
    }
    // Each cycle's yardstick is the median duration of the found cycles around it (up to switchingCycleYardstickHalfWidth on
    // each side, itself excluded), taken once from the cycles as found. A yardstick of the cycles as they are being merged
    // grows with every merge and merges the record away: on the drives AFE record (2048 samples, 12-13 per cycle) the
    // 12-sample neighbour of the 37-sample cycle read 24.5 samples as its neighbours' mean, merged, and the merging went on
    // through 51 cycles (157 -> 108). The median of the neighbourhood ignores the record's few broken cycles and follows a
    // variable-frequency record (CRM), whose cycles change smoothly.
    constexpr size_t switchingCycleYardstickHalfWidth = 4;
    std::vector<double> yardsticks(numberCycles);
    for (size_t cycleIndex = 0; cycleIndex < numberCycles; ++cycleIndex) {
        std::vector<double> around;
        size_t first = cycleIndex > switchingCycleYardstickHalfWidth ? cycleIndex - switchingCycleYardstickHalfWidth : 0;
        size_t last = std::min(numberCycles - 1, cycleIndex + switchingCycleYardstickHalfWidth);
        for (size_t other = first; other <= last; ++other) {
            if (other != cycleIndex) {
                around.push_back(durations[other]);
            }
        }
        std::sort(around.begin(), around.end());
        size_t middle = around.size() / 2;
        yardsticks[cycleIndex] = around.size() % 2 == 1 ? around[middle] : (around[middle - 1] + around[middle]) / 2;
    }
    // The smaller of the fall into valley `valleyIndex` (from the highest sample since the previous valley, or the
    // record's start) and the rise out of it (to the highest sample before the next valley, or the record's end).
    auto prominence = [&](size_t valleyIndex) {
        size_t before = valleyIndex > 0 ? valleys[valleyIndex - 1] : 0;
        size_t after = valleyIndex + 1 < valleys.size() ? valleys[valleyIndex + 1] : data.size() - 1;
        double peakBefore = *std::max_element(data.begin() + static_cast<std::ptrdiff_t>(before), data.begin() + static_cast<std::ptrdiff_t>(valleys[valleyIndex]) + 1);
        double peakAfter = *std::max_element(data.begin() + static_cast<std::ptrdiff_t>(valleys[valleyIndex]), data.begin() + static_cast<std::ptrdiff_t>(after) + 1);
        return std::min(peakBefore, peakAfter) - data[valleys[valleyIndex]];
    };

    // (b) A cycle shorter than half its yardstick loses the less prominent of its two valleys (one pass over the cycles as
    // found; the merged cycle keeps the yardstick of the cycle it starts with).
    std::vector<bool> dropped(valleys.size(), false);
    for (size_t cycleIndex = 0; cycleIndex < numberCycles; ++cycleIndex) {
        if (durations[cycleIndex] < 0.5 * yardsticks[cycleIndex] && !dropped[cycleIndex] && !dropped[cycleIndex + 1]) {
            dropped[prominence(cycleIndex) < prominence(cycleIndex + 1) ? cycleIndex : cycleIndex + 1] = true;
        }
    }
    std::vector<size_t> kept;
    std::vector<double> keptYardsticks;
    for (size_t valleyIndex = 0; valleyIndex < valleys.size(); ++valleyIndex) {
        if (!dropped[valleyIndex]) {
            kept.push_back(valleys[valleyIndex]);
            if (valleyIndex < numberCycles) {
                keptYardsticks.push_back(yardsticks[valleyIndex]);
            }
        }
    }
    if (kept.size() < 3) {
        Types::fail(ErrorCode::CALCULATION_INVALID_RESULT,
            "Switching cycles: merging the cycles far shorter than their neighbours left " + std::to_string(kept.size()) + " valleys");
    }
    // A dropped first valley leaves the record's first kept cycle with no yardstick of its own: it takes the next one's.
    while (keptYardsticks.size() < kept.size() - 1) {
        keptYardsticks.insert(keptYardsticks.begin(), keptYardsticks.front());
    }
    while (keptYardsticks.size() > kept.size() - 1) {
        keptYardsticks.pop_back();
    }

    // (a) A cycle k = round(duration / yardstick) >= 2 times as long: cut at the samples nearest to equal times.
    std::vector<size_t> regularized{kept.front()};
    for (size_t cycleIndex = 0; cycleIndex + 1 < kept.size(); ++cycleIndex) {
        double startTime = time[kept[cycleIndex]];
        double cycleDuration = time[kept[cycleIndex + 1]] - startTime;
        double periods = std::round(cycleDuration / keptYardsticks[cycleIndex]);
        if (periods >= 2) {
            for (double part = 1; part < periods; part += 1) {
                double target = startTime + cycleDuration * part / periods;
                auto upper = std::lower_bound(time.begin() + static_cast<std::ptrdiff_t>(kept[cycleIndex]),
                                              time.begin() + static_cast<std::ptrdiff_t>(kept[cycleIndex + 1]), target);
                size_t nearest = static_cast<size_t>(upper - time.begin());
                if (nearest > 0 && target - time[nearest - 1] < time[nearest] - target) {
                    nearest -= 1;
                }
                if (!(nearest > regularized.back()) || !(nearest < kept[cycleIndex + 1])) {
                    Types::fail(ErrorCode::CALCULATION_INVALID_RESULT,
                        "Switching cycles: cycle " + std::to_string(cycleIndex) + " spans " + std::to_string(periods) +
                        " of its neighbours' periods but has too few samples (" + std::to_string(kept[cycleIndex + 1] - kept[cycleIndex]) + ") to be cut into them");
                }
                regularized.push_back(nearest);
            }
        }
        regularized.push_back(kept[cycleIndex + 1]);
    }
    return regularized;
}

// The envelope at each switching cycle: the record's time average over the cycles centred on it,
// 2h + 1 of them with h = (number of cycles) / 128 (fewer at the record's edges, keeping the window
// centred). The record's valleys are samples, not the flux's true valleys, so one cycle's span differs
// from its period by up to a sample and its own average keeps a residue of its ripple (a few percent
// of the ripple at ~15 samples per cycle). That residue changes from cycle to cycle, and the dB/dt
// models would price it as a switching-rate jitter on the envelope (twice the envelope's iGSE loss on
// a 16384-sample record). Averaging over 2h + 1 cycles divides it by about 2h + 1. The window, 1/64 of
// the record, rounds the envelope's own extremes: a rectified line's zero-crossing cusp rises by
// about 2.5 % of its peak (pi / 128), a smooth extreme moves by less than 0.1 %.
template <class Types>
std::vector<double> Signals<Types>::calculate_switching_cycles_envelope(const std::vector<double>& time, const std::vector<double>& data, const std::vector<size_t>& valleys) {
    if (data.size() != time.size() || valleys.size() < 2 || valleys.back() >= data.size()) {
        Types::fail(ErrorCode::INVALID_INPUT,
            "Switching cycles envelope: the record has " + std::to_string(data.size()) + " samples, " + std::to_string(time.size()) +
            " time points and " + std::to_string(valleys.size()) + " valleys");
    }
    // Running integral of the piecewise-linear record.
    std::vector<double> integral(data.size(), 0.0);
    for (size_t i = 1; i < data.size(); ++i) {
        integral[i] = integral[i - 1] + (data[i - 1] + data[i]) / 2 * (time[i] - time[i - 1]);
    }
    size_t numberCycles = valleys.size() - 1;
    size_t halfWindow = static_cast<size_t>(std::floor(static_cast<double>(numberCycles) / 128.0));
    std::vector<double> averages;
    for (size_t cycleIndex = 0; cycleIndex < numberCycles; ++cycleIndex) {
        size_t cyclesAfter = numberCycles - 1 - cycleIndex;
        size_t h = std::min({halfWindow, cycleIndex, cyclesAfter});
        size_t start = valleys[cycleIndex - h];
        size_t end = valleys[cycleIndex + h + 1];
        averages.push_back((integral[end] - integral[start]) / (time[end] - time[start]));
    }
    return averages;
}

template <class Types>
double Signals<Types>::get_switching_frequency(const OperatingPointExcitation& excitation) {
    // The switching frequency of an excitation is its frequency, unless its current is a line-cycle
    // record: a record of repeated switching cycles (find_switching_cycle_valleys) described at the
    // frequency of its period, the line. Its switching frequency is then the rate of its cycles. The
    // record is read from its waveform at any excitation frequency, whether or not a processed copy
    // cached the waveform's spectrum (ABT #1764: a fixed f < 400 Hz gate gave a DMC record swept to 500 Hz
    // no line bias, and an unprocessed 50 Hz copy returned 50 Hz for want of cached harmonics: mu 300
    // instead of ~104 on an MPP 300 toroid, B 1.02 T instead of 0.35 T, 16.3 W instead of 1.74 W).
    double frequency = excitation.get_frequency();
    // The current, its waveform and its time axis are read in place (the plain getters return copies).
    const auto& current = Types::current_ref(excitation);
    if (!current) {
        return frequency;
    }
    const auto& currentWaveform = Types::waveform_ref(*current);
    if (!currentWaveform) {
        return frequency;
    }
    const auto& waveform = currentWaveform.value();
    const auto& timeOptional = Types::time_ref(waveform);
    if (!timeOptional) {
        return frequency;  // an equidistant waveform is one period of its frequency, not a record
    }
    const auto& time = timeOptional.value();
    if (time.size() < 2) {
        return frequency;
    }
    // A record that spans that many periods of the excitation's frequency already carries the switching
    // frequency as its frequency (Kirchhoff's PFC/Vienna records do).
    if ((time.back() - time.front()) * frequency >= static_cast<double>(minimumSwitchingCyclesInRecord)) {
        return frequency;
    }
    // The rest reads only the record's time axis, its samples and the frequency: a record read again (every trial count
    // of a turns solve reads the same current) is answered from this thread's last few, compared bit for bit. A record
    // whose cycles throw stores nothing.
    struct SwitchingFrequencyMemoEntry {
        double frequency;
        std::vector<double> time;
        std::vector<double> data;
        double switchingFrequency;
    };
    constexpr size_t switchingFrequencyMemoCapacity = 4;
    constexpr size_t switchingFrequencyMemoMinimumSamples = 1024;
    thread_local std::vector<SwitchingFrequencyMemoEntry> switchingFrequencyMemo;
    const auto& data = waveform.get_data();
    const bool memoised = data.size() >= switchingFrequencyMemoMinimumSamples;
    if (memoised) {
        for (const auto& entry : switchingFrequencyMemo) {
            if (same_bits(entry.frequency, frequency) && entry.time.size() == time.size() &&
                entry.data.size() == data.size() &&
                std::memcmp(entry.time.data(), time.data(), time.size() * sizeof(double)) == 0 &&
                std::memcmp(entry.data.data(), data.data(), data.size() * sizeof(double)) == 0) {
                return entry.switchingFrequency;
            }
        }
    }
    double switchingFrequency = Helpers::record_switching_frequency(time, data, frequency);
    if (memoised) {
        if (switchingFrequencyMemo.size() >= switchingFrequencyMemoCapacity) {
            switchingFrequencyMemo.erase(switchingFrequencyMemo.begin());
        }
        switchingFrequencyMemo.push_back({frequency, time, data, switchingFrequency});
    }
    return switchingFrequency;
}

// `waveform` resampled to a power of 2 when it has another number of samples, in the current and the voltage.
// The harmonics and processed data of a resampled current are recomputed.
template <class Types>
void Signals<Types>::make_waveform_size_power_of_two(OperatingPointExcitation& excitation, double frequency, const SamplingOptions& options) {
    // A signal that carries only `processed` (RMS/peak) without a waveform has nothing to resample.
    if (auto currentOptional = excitation.get_current()) {
        auto& current = currentOptional.value();
        if (auto currentWaveformOptional = current.get_waveform()) {
            const auto& currentWaveform = currentWaveformOptional.value();
            if (!Helpers::is_size_power_of_2(currentWaveform.get_data())) {
                auto currentSampledWaveform = Helpers::sample(options, currentWaveform, frequency);
                current.set_waveform(currentSampledWaveform);
                current.set_harmonics(Helpers::harmonics_of(options, currentWaveform, currentSampledWaveform, frequency));
                current.set_processed(Helpers::processed_of(options, current, currentSampledWaveform, true, current.get_processed()));
                excitation.set_current(std::move(currentOptional));
            }
        }
    }
    if (auto voltageOptional = excitation.get_voltage()) {
        auto& voltage = voltageOptional.value();
        if (auto voltageWaveformOptional = voltage.get_waveform()) {
            const auto& voltageWaveform = voltageWaveformOptional.value();
            if (!Helpers::is_size_power_of_2(voltageWaveform.get_data())) {
                auto voltageSampledWaveform = Helpers::sample(options, voltageWaveform, frequency);
                voltage.set_waveform(voltageSampledWaveform);
                excitation.set_voltage(std::move(voltageOptional));
            }
        }
    }
}

template <class Types>
std::vector<size_t> Signals<Types>::get_main_harmonic_indexes(const Harmonics& harmonics, double harmonicAmplitudeThreshold,
                                                              std::optional<size_t> mainHarmonicIndex) {
    return Helpers::get_main_harmonic_indexes(harmonics, harmonicAmplitudeThreshold, mainHarmonicIndex);
}

} // namespace fourier
