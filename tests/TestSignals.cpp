// Arithmetic, calculus, volt-seconds, power and switching-cycle records.
#include "fourier/Fft.h"
#include "TestTypes.h"

#include <cmath>
#include <complex>
#include <vector>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

SignalDescriptor signal(const Waveform& waveform) {
    SignalDescriptor descriptor;
    descriptor.set_waveform(waveform);
    return descriptor;
}

// Whatever `call` throws, by its code: the message is for people.
template <class Call>
std::optional<fourier::ErrorCode> refusal(Call&& call) {
    try {
        call();
    }
    catch (const fourier::Error& error) {
        CHECK(std::string(error.what()).size() > 0);
        return error.code();
    }
    return std::nullopt;
}

} // namespace

TEST_CASE("The integral of the derivative of a sine is the sine", "[signals][calculus]") {
    const double frequency = 1e5;
    auto sine = Signals::calculate_sampled_waveform(Signals::create_waveform(WaveformLabel::SINUSOIDAL, 2, frequency), frequency);
    auto slope = Signals::calculate_derivative_waveform(sine);
    CHECK_THAT(*std::max_element(slope.get_data().begin(), slope.get_data().end()), WithinRel(2 * kPi * frequency, 1e-3));
    auto back = Signals::calculate_integral_waveform(slope, true);
    REQUIRE(back.get_data().size() == sine.get_data().size());
    double mean = Signals::calculate_waveform_average(sine, frequency);
    for (size_t i = 0; i < sine.get_data().size(); ++i) {
        CHECK_THAT(back.get_data()[i], WithinAbs(sine.get_data()[i] - mean, 0.03));
    }
}

TEST_CASE("Adding and subtracting signals undo each other", "[signals][arithmetic]") {
    const double frequency = 5e4;
    auto a = signal(Signals::create_waveform(WaveformLabel::TRIANGULAR, 4, frequency, 0.3, 1));
    auto b = signal(Signals::create_waveform(WaveformLabel::SINUSOIDAL, 3, frequency));
    auto back = Signals::subtract_signals(Signals::add_signals(a, b, frequency), b, frequency);
    auto sampled = Signals::calculate_sampled_waveform(a.get_waveform().value(), frequency);
    REQUIRE(back.get_waveform()->get_data().size() == sampled.get_data().size());
    for (size_t i = 0; i < sampled.get_data().size(); ++i) {
        CHECK_THAT(back.get_waveform()->get_data()[i], WithinAbs(sampled.get_data()[i], 1e-12));
    }
    CHECK(back.get_harmonics());
    CHECK(back.get_processed());
}

TEST_CASE("A signal in phase with its resistance gives V x I", "[signals][power]") {
    OperatingPointExcitation excitation;
    excitation.set_frequency(1e5);
    auto sampledSine = [](double peakToPeak) {
        return Signals::calculate_sampled_waveform(Signals::create_waveform(WaveformLabel::SINUSOIDAL, peakToPeak, 1e5), 1e5);
    };
    excitation.set_voltage(signal(sampledSine(20)));
    CHECK(refusal([&] { Signals::calculate_instantaneous_power(excitation); }) == fourier::ErrorCode::MISSING_DATA);
    excitation.set_current(signal(sampledSine(4)));
    CHECK_THAT(Signals::calculate_instantaneous_power(excitation), WithinRel(10. * 2. / 2, 1e-3));
}

TEST_CASE("Volt-second balance: a balanced voltage passes, a biased or constant one is refused", "[signals][volt-seconds]") {
    const double frequency = 1e5;
    auto rectangle = Signals::calculate_sampled_waveform(Signals::create_waveform(WaveformLabel::RECTANGULAR, 100, frequency, 0.25), frequency);
    CHECK_FALSE(refusal([&] { Signals::check_volt_second_balance(rectangle, "winding"); }));
    CHECK(refusal([&] { Signals::check_volt_second_balance(Signals::sum_waveform(rectangle, 60), "winding"); }) ==
          fourier::ErrorCode::INVALID_INPUT);
    CHECK(refusal([&] { Signals::check_volt_second_balance(Signals::sum_waveform(Signals::multiply_waveform(rectangle, 0), 5), "winding"); }) ==
          fourier::ErrorCode::INVALID_INPUT);
}

TEST_CASE("Peak volt-seconds of a sine are its amplitude over omega", "[signals][volt-seconds]") {
    OperatingPointExcitation excitation;
    excitation.set_frequency(1e5);
    excitation.set_voltage(signal(Signals::create_waveform(WaveformLabel::SINUSOIDAL, 20, 1e5)));
    CHECK_THAT(Signals::calculate_max_volt_seconds(excitation), WithinRel(10 / (2 * kPi * 1e5), 5e-3));
}

TEST_CASE("Removing a resistive drop subtracts R x i", "[signals][resistive-drop]") {
    const double frequency = 1e5;
    OperatingPointExcitation excitation;
    excitation.set_frequency(frequency);
    auto current = Signals::calculate_sampled_waveform(Signals::create_waveform(WaveformLabel::TRIANGULAR, 2, frequency, 0.5, 3), frequency);
    excitation.set_current(signal(current));
    excitation.set_voltage(signal(Signals::multiply_waveform(current, 0.5)));  // a pure 0.5 Ohm resistor
    auto rest = Signals::remove_resistive_drop(excitation, 0.5).get_voltage()->get_waveform().value();
    for (double value : rest.get_data()) {
        CHECK_THAT(value, WithinAbs(0, 1e-12));
    }
    CHECK(refusal([&] { Signals::remove_resistive_drop(excitation, -1); }) == fourier::ErrorCode::INVALID_INPUT);
}

TEST_CASE("Scaling the time axis moves the harmonics with it", "[signals][frequency]") {
    OperatingPointExcitation excitation;
    excitation.set_frequency(1e5);
    excitation.set_current(signal(Signals::create_waveform(WaveformLabel::TRIANGULAR, 2, 1e5)));
    Signals::scale_time_to_frequency(excitation, 2e5, false, true);
    CHECK(excitation.get_frequency() == 2e5);
    CHECK_THAT(excitation.get_current()->get_harmonics()->get_frequencies()[1], WithinRel(2e5, 1e-9));
}

TEST_CASE("A record of switching cycles on a line period is read at its switching rate", "[signals][records]") {
    const double line = 50;
    const int cycles = 200, perCycle = 40;
    std::vector<double> time, data;
    for (int i = 0; i <= cycles * perCycle; ++i) {
        double phase = double(i % perCycle) / perCycle;
        time.push_back(i / (line * cycles * perCycle));
        data.push_back(10 + (phase < 0.4 ? phase / 0.4 : (1 - phase) / 0.6));
    }
    Waveform record;
    record.set_time(time);
    record.set_data(data);
    OperatingPointExcitation excitation;
    excitation.set_frequency(line);
    excitation.set_current(signal(record));
    CHECK_THAT(Signals::get_switching_frequency(excitation), WithinRel(line * cycles, 1e-9));
    auto valleys = Signals::find_switching_cycle_valleys(time, data);
    REQUIRE(valleys);
    for (double level : Signals::calculate_switching_cycles_envelope(time, data, valleys.value())) {
        CHECK_THAT(level, WithinAbs(10.5, 0.02));
    }
    excitation.set_frequency(line * cycles);  // already described at its switching rate
    CHECK(Signals::get_switching_frequency(excitation) == line * cycles);
}

TEST_CASE("Processed data that cannot define a waveform is refused, never completed", "[signals][refusals]") {
    ProcessedWaveform processed;
    processed.set_label(WaveformLabel::CUSTOM);
    CHECK(refusal([&] { Signals::throw_if_processed_cannot_define_waveform(processed, "current"); }) == fourier::ErrorCode::MISSING_DATA);
    processed.set_label(WaveformLabel::RECTANGULAR);
    processed.set_peak_to_peak(3);
    CHECK(refusal([&] { Signals::throw_if_processed_cannot_define_waveform(processed, "current"); }) == fourier::ErrorCode::MISSING_DATA);
    processed.set_duty_cycle(0.3);
    CHECK_FALSE(refusal([&] { Signals::throw_if_processed_cannot_define_waveform(processed, "current"); }));
    CHECK(refusal([&] { Signals::standardize_waveform(SignalDescriptor(), 1e5); }) == fourier::ErrorCode::MISSING_DATA);
}

TEST_CASE("A refusal is a fourier::Error, never a std::runtime_error a solver would swallow", "[signals][refusals]") {
    STATIC_CHECK_FALSE(std::is_base_of_v<std::runtime_error, fourier::Error>);
    STATIC_CHECK(std::is_base_of_v<std::exception, fourier::Error>);
}

TEST_CASE("The FFT of a cosine is its two lines, and the inverse gives the samples back", "[fft]") {
    const size_t N = 64;
    std::vector<std::complex<double>> samples(N);
    for (size_t n = 0; n < N; ++n) {
        samples[n] = 3.0 + 2.0 * std::cos(2 * 3.14159265358979323846 * 5 * n / N);
    }
    auto spectrum = samples;
    fourier::fft(spectrum);
    for (size_t k = 0; k < N; ++k) {
        const double expected = k == 0 ? 3.0 * N : (k == 5 || k == N - 5) ? 1.0 * N : 0.0;
        CHECK(std::abs(spectrum[k] - expected) < 1e-11);
    }
    fourier::ifft(spectrum);
    for (size_t n = 0; n < N; ++n) {
        CHECK(std::abs(spectrum[n] - samples[n]) < 1e-13);
    }
}
