// fourier::Signals: the waveform and signal processing every power electronics tool needs.
//
// It works on the PEAS signal types (Waveform, Harmonics, ProcessedWaveform, SignalDescriptor, OperatingPointExcitation).
// Each project generates its own C++ classes from the PEAS schemas (MAS::Waveform, CAS::Waveform, ...), so Signals is a
// template over that set: a project names its types once (fourier/Types.h), instantiates once (fourier/Signals.ipp) and
// passes its own objects in, without converting them.
//
// Every function is static and reads nothing but its arguments: what a project configures is passed as a parameter.
#pragma once

#include "fourier/Types.h"

#include <complex>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace fourier {

// How signals are sampled and their harmonics listed, for the functions that produce new signals.
struct SamplingOptions {
    size_t numberPointsSampledWaveforms = 128;
    bool trimHarmonics = true;
    // Harmonics whose share of the winding loss is provably below this are left out of an imported waveform's list.
    double harmonicTrimLossShare = 1e-4;
};

template <class Types>
struct SignalsHelpers;

template <class Types>
class Signals {
  public:
    using Waveform = typename Types::Waveform;
    using ProcessedWaveform = typename Types::ProcessedWaveform;
    using Harmonics = typename Types::Harmonics;
    using SignalDescriptor = typename Types::SignalDescriptor;
    using OperatingPointExcitation = typename Types::OperatingPointExcitation;
    using WaveformLabel = typename Types::WaveformLabel;

    static Waveform create_waveform(ProcessedWaveform processed,
                                         double frequency,
                                         size_t numberPointsSampledWaveforms = 128);

    // phase: radians, applied to SINUSOIDAL waveforms only (positive phase
    // advances the waveform). Ignored for non-sinusoidal labels (use `skew`).
    static Waveform create_waveform(WaveformLabel label,
                                         double peakToPeak,
                                         double frequency,
                                         double dutyCycle = 0.5,
                                         double offset = 0,
                                         double deadTime = 0,
                                         double skew = 0,
                                         double phase = 0,
                                         size_t numberPointsSampledWaveforms = 128);

    // Throws std::invalid_argument unless the axis spans exactly one period of `frequency` (within
    // 0.1 %), closed [t0, t0 + T] or, on a uniform axis, open [t0, t0 + T - dt]; true when open.
    static bool check_time_axis_spans_one_period(const std::vector<double>& time, double frequency);

    static Waveform calculate_sampled_waveform(Waveform waveform,
                                                    double frequency,
                                                    std::optional<size_t> numberPoints = std::nullopt,
                                                    size_t numberPointsSampledWaveforms = 128,
                                                    std::optional<size_t> maximumNumberPoints = std::nullopt);

    // Exact complex Fourier coefficients c_0..c_numberHarmonics of the PERIODIC piecewise-linear
    // waveform through the knots (time[i], data[i]), period = time.back() - time.front(), the
    // period closing with a step from data.back() to data.front() when they differ.
    // Closed form per segment, no sampling, so no aliasing (ABT #1460):
    //   c_k = 1/(j 2 pi k) * sum_segments dv * exp(-j w_k t_mid) * sinc(w_k dt / 2)
    // A repeated sample (dt = 0, dv = 0) contributes nothing; a step (dt = 0, dv != 0) is the
    // dt -> 0 limit of the same term, exactly. Time running backwards throws.
    // Amplitudes in MAS convention are |c_0| and 2 |c_k|.
    static std::vector<std::complex<double>> calculate_exact_fourier_coefficients(const std::vector<double>& time,
                                                                                  const std::vector<double>& data,
                                                                                  size_t numberHarmonics);

    // Complex Fourier coefficients c_0..c_K of one period of a waveform, by harmonic index k
    // (frequency k * excitation frequency), referred to the waveform's first instant:
    //   x(t) = c_0 + sum_k 2 Re(c_k exp(+j 2 pi k (t - timeOrigin) / period)).
    // The ONE source of every harmonic's amplitude (calculate_harmonics_data: |c_0|, 2 |c_k|) and
    // phase (calculate_harmonic_phasor), so the two can never disagree (ABT #1880). The method
    // and period rule are those listed under calculate_harmonics_data below: open uniform axis
    // = samples (period N dt), closed axis = knots (period = span), denser = knots too, no axis
    // = plain DFT of the samples (period 1 / frequency).
    struct FourierSeries {
        std::vector<std::complex<double>> coefficients;
        double timeOrigin;  // s, the instant the coefficients are referred to
        double period;      // s, the period the coefficients were computed over
    };
    static FourierSeries calculate_fourier_series(const Waveform& waveform,
                                                  double frequency,
                                                  size_t numberPointsSampledWaveforms = 128);

    // Peak phasor X of the harmonic at harmonicFrequency, x(t) = Re(X exp(+j w t)) with t the
    // waveform's own (absolute) time: X = 2 c_k (X = c_0 at DC) from calculate_fourier_series, k =
    // harmonicFrequency / frequency, rotated from the series' time origin to t = 0. |X| is the
    // MAS amplitude of that harmonic. Throws when harmonicFrequency is not a multiple of frequency
    // (to 1e-6 of the fundamental) or k is beyond the series. A waveform without a time axis is
    // sampled over one period first, as calculate_harmonics_data of the sampled waveform
    // does when it lists its harmonics.
    static std::complex<double> calculate_harmonic_phasor(const FourierSeries& series,
                                                          double frequency,
                                                          double harmonicFrequency);
    static std::complex<double> calculate_harmonic_phasor(const Waveform& waveform,
                                                          double frequency,
                                                          double harmonicFrequency,
                                                          size_t numberPointsSampledWaveforms = 128);
    // The series calculate_harmonic_phasor(waveform, ...) takes its phasors from: a waveform
    // without a time axis is sampled over one period first.
    static FourierSeries calculate_waveform_fourier_series(const Waveform& waveform,
                                                           double frequency,
                                                           size_t numberPointsSampledWaveforms = 128);

    // Relative tolerance a MAS harmonics list and its waveform are held to (ABT #1880): a listed
    // amplitude a needs a waveform phasor |X| >= harmonicConsistencyTolerance * a to have a phase.
    static constexpr double harmonicConsistencyTolerance = 1e-6;
    // Largest MAS amplitude of the series, max(|c_0|, 2 |c_k|): the scale a harmonic is zero on.
    static double calculate_largest_harmonic_amplitude(const FourierSeries& series);
    // A harmonic that is zero both in the list (listedAmplitude) and in the waveform (phasor):
    // both below harmonicConsistencyTolerance times the waveform's largest harmonic. It carries
    // no current, so it contributes nothing whatever its phase, and it has no phase to take.
    static bool is_zero_harmonic(const FourierSeries& series, double listedAmplitude, std::complex<double> phasor);
    // The same test on the series' calculate_largest_harmonic_amplitude, taken once by a caller that tests many harmonics
    // of one series.
    static bool is_zero_harmonic(double largestHarmonicAmplitude, double listedAmplitude, std::complex<double> phasor);
    // Whether a MAS harmonics list is labelled by order: every entry at an integer multiple k * frequency (to 1e-6
    // of the order, the tolerance calculate_harmonic_phasor reads an order with). The list need not hold every
    // order: an imported waveform's trimmed list keeps the DC, the fundamental and its main harmonics only, each
    // still labelled k * frequency. A list labelled otherwise cannot be read by order;
    // MKF wrote such lists before ABT #1880 (k / (127 dt) for 128 open samples of step dt: 100787.4 Hz for
    // harmonic 1 of 100 kHz), so saved MAS files carry them.
    static bool harmonics_are_labelled_by_order(const Harmonics& harmonics, double frequency);

    // Harmonics 0..K of a waveform (ABT #1460):
    //  - with a time axis and fewer knots than numberPointsSampledWaveforms: the exact series of
    //    its piecewise-linear knots (calculate_exact_fourier_coefficients), K = N/2;
    //  - a sampled waveform (is_waveform_sampled: N uniform samples on [t0, t0 + N dt)): the
    //    exact series of the periodic linear interpolant of the samples, which is the N-point
    //    DFT times sinc^2(pi k / N), K = N/2; N points on an uneven time axis, or on a CLOSED
    //    uniform axis ([t0, t0 + T], last point = first), are knots, as above (ABT #1879);
    //  - denser knots than N that are not a sampled waveform: the exact series of the knots,
    //    K = M/2 with M the knot count rounded up to a power of 2, computed in O(M log M) (the
    //    knots' interpolant on M uniform instants plus the exact remainder of every knot between
    //    two of them, ABT #2575);
    //  - no time axis: samples only, no knots to be exact about: the plain DFT, harmonics
    //    0..N/2-1, as before.
    // The coefficients come from calculate_fourier_series, the same ones that give the phases
    // (calculate_harmonic_phasor): amplitude and phase of a harmonic are one complex number.
    // ABT #3279: an imported waveform's list is trimmed (trimHarmonics) only of harmonics whose winding-loss share is
    // provably below harmonicTrimLossShare for ANY conductor (trim_harmonics_by_loss_bound), so it never drops a harmonic
    // the winding-loss rule (get_winding_loss_harmonic_frequencies) needs. MKF passes one tenth of its winding-loss
    // tolerance; the default here is that tenth of the default tolerance.
    static constexpr double harmonicTrimShareOfWindingLossTolerance = 0.1;
    static Harmonics trim_harmonics_by_loss_bound(const Harmonics& harmonics, double harmonicTrimLossShare);
    static Harmonics calculate_harmonics_data(const Waveform& waveform,
                                                   double frequency,
                                                   bool trimHarmonics = true,
                                                   double harmonicTrimLossShare = 1e-4,
                                                   size_t numberPointsSampledWaveforms = 128);

    // RMS of the harmonics at or above minimumFrequency (Hz, > 0): sqrt(sum a_k^2 / 2) over the
    // listed harmonics with f_k >= minimumFrequency, a_k their MAS (peak) amplitudes. A line-
    // frequency choke's switching ripple is the RMS of its current's harmonics from N times the
    // line frequency up. With harmonicAmplitudeThreshold, only the main harmonics count: those
    // get_main_harmonic_indexes keeps (amplitude x sqrt(f) at least the threshold times the largest).
    // Throws
    // CalculationException(HARMONICS_NONE_AT_OR_ABOVE_FREQUENCY) when no harmonic counts: the list
    // has none at or above minimumFrequency, or none of those is a main harmonic.
    static double calculate_harmonics_rms(const Harmonics& harmonics,
                                          double minimumFrequency,
                                          std::optional<double> harmonicAmplitudeThreshold = std::nullopt);

    static ProcessedWaveform calculate_processed_data(Waveform waveform,
                                                           double frequency,
                                                           bool includeAdvancedData = true,
                                                           std::optional<ProcessedWaveform> processed = std::nullopt,
                                                           bool trimHarmonics = true,
                                                           double harmonicTrimLossShare = 1e-4,
                                                           size_t numberPointsSampledWaveforms = 128);
    static ProcessedWaveform calculate_processed_data(SignalDescriptor excitation,
                                                           Waveform sampledWaveform,
                                                           bool includeAdvancedData = true,
                                                           std::optional<ProcessedWaveform> processed = std::nullopt,
                                                           size_t numberPointsSampledWaveforms = 128);
    static ProcessedWaveform calculate_processed_data(Harmonics harmonics,
                                                           Waveform waveform,
                                                           bool includeAdvancedData = true,
                                                           std::optional<ProcessedWaveform> processed = std::nullopt,
                                                           size_t numberPointsSampledWaveforms = 128,
                                                           std::optional<Waveform> givenWaveform = std::nullopt);
    // `waveform` is what is measured (peaks, the label guess); `givenWaveform` is the waveform as
    // its producer gave it, before any sampling, when that differs. A label's vertex layout is
    // checked on, and its offset and duty are read off, the given waveform when it is not a
    // sample; a sampled or compressed copy is never held to the label's layout (ABT #1878).
    static ProcessedWaveform calculate_basic_processed_data(const Waveform& waveform,
                                                                 size_t numberPointsSampledWaveforms = 128,
                                                                 const std::optional<Waveform>& givenWaveform = std::nullopt);

    // Waveform-shape helpers (ported alongside the DSP entry points above).
    static bool is_waveform_sampled(const Waveform& waveform, size_t numberPointsSampledWaveforms = 128);
    static bool is_waveform_imported(const Waveform& waveform, size_t numberPointsSampledWaveforms = 128);
    // The level a processed waveform's AC part swings about, as the AC-peak readers subtract it
    // from the peak (ABT #2718): the midpoint (max + min) / 2 of the shapes whose offset is their
    // mean (triangular, rectangular, secondary rectangular, sinusoidal, custom), from the positive
    // and negative peaks, or from the shape when they are absent; the offset itself for the shapes
    // whose offset is a shape parameter (unipolar, flyback, dead-time, bipolar). Throws for a
    // custom waveform without its peaks: it has no shape to read the midpoint from.
    static double calculate_swing_centre(const ProcessedWaveform& processed);
    // The same for a signal: a custom processed block given without its peaks (the schema allows
    // it) takes the midpoint of the signal's own waveform, the data the shape is known from.
    static double calculate_swing_centre(const SignalDescriptor& signal);
    // The amplitude of a signal's AC part: half its swing (ABT #1806, #3765). NOT the processed peak less
    // the swing centre: that peak is the larger of |max| and |min|, so with a negative centre the two add up
    // instead of cancelling. Without a peak to peak it is the peak less the centre's MAGNITUDE, which is the
    // same number: max(|c + a|, |c - a|) = |c| + a.
    static double calculate_ac_amplitude(const SignalDescriptor& signal);
    // Keeps only the corners of a waveform (points where the slope changes) and closes it
    // periodically. Without a frequency the axis is taken as sampled, open by one step
    // ([t0, t0 + T - dt]), and the first sample is appended at t_N-1 + dt. With the excitation
    // frequency a closed axis ([t0, t0 + T], which may also hold 128 points) is recognised: it
    // already ends at t0 + T and gets no extra point; appending one stretched it to T + dt
    // (ABT #1467). Any other axis is closed as before; the span is not validated here.
    static Waveform compress_waveform(const Waveform& waveform, std::optional<double> frequency = std::nullopt);
    static WaveformLabel try_guess_waveform_label(const Waveform& waveform, size_t numberPointsSampledWaveforms = 128);
    static double try_guess_duty_cycle(const Waveform& waveform,
                                       WaveformLabel label = WaveformLabel::CUSTOM,
                                       double frequency = 0,
                                       size_t numberPointsSampledWaveforms = 128);

    static OperatingPointExcitation complete_excitation(Waveform currentWaveform,
                                                             Waveform voltageWaveform,
                                                             double switchingFrequency,
                                                             std::string name = "",
                                                             bool trimHarmonics = true,
                                                             double harmonicTrimLossShare = 1e-4,
                                                             size_t numberPointsSampledWaveforms = 128);

    // ----- Signals and excitations: arithmetic, calculus, volt-seconds, power, records -----

    // Time average over the waveform's period. Without a frequency the axis is taken as closed
    // ([t0, t0 + T]) and integrated by trapezoids. With the excitation frequency an axis that is
    // open by one step ([t0, t0 + T - dt], the sampled convention, uniform only) is recognised
    // (check_time_axis_spans_one_period) and averaged as the sampled waveform it
    // is: each sample holds until the next, the last until t0 + T, so the mean of N uniform samples
    // is their sum / N, the same convention calculate_integral_waveform integrates with (ABT #1713).
    static double calculate_waveform_average(const Waveform& waveform, std::optional<double> frequency = std::nullopt);
    static Waveform multiply_waveform(Waveform waveform, double scalarValue);
    static Waveform sum_waveform(Waveform waveform, double scalarValue);
    // Pointwise add two waveforms. Both must have the same number of data points.
    // Time vector is taken from `a` (must be aligned with `b`).
    static Waveform add_waveforms(Waveform a, const Waveform& b);
    // Pointwise subtract: returns a - b. Same length requirement.
    static Waveform subtract_waveforms(Waveform a, const Waveform& b);
    // Circularly shift waveform samples by `samples` positions to the right
    // (i.e. delay by samples * dt). Negative values shift left (advance).
    // Operates on the data vector only; time vector (if any) is preserved.
    static Waveform shift_waveform(Waveform waveform, int samples);
    // SignalDescriptor wrappers: perform the op on the underlying sampled
    // waveform and recompute harmonics and processed data at `frequency`.
    static SignalDescriptor add_signals(const SignalDescriptor& a, const SignalDescriptor& b, double frequency, const SamplingOptions& options = {});
    static SignalDescriptor subtract_signals(const SignalDescriptor& a, const SignalDescriptor& b, double frequency, const SamplingOptions& options = {});
    static SignalDescriptor shift_signal(const SignalDescriptor& s, int samples, double frequency, const SamplingOptions& options = {});
    static SignalDescriptor add_offset_to_excitation(SignalDescriptor signalDescriptor,
                                                             double offset,
                                                             double frequency, const SamplingOptions& options = {});
    static OperatingPointExcitation get_excitation_with_proportional_current(OperatingPointExcitation excitation, double proportion, const SamplingOptions& options = {});
    static OperatingPointExcitation get_excitation_with_proportional_voltage(OperatingPointExcitation excitation, double proportion, const SamplingOptions& options = {});
    static Waveform calculate_derivative_waveform(Waveform waveform, const SamplingOptions& options = {});
    static Waveform calculate_integral_waveform(Waveform waveform, bool subtractAverage=false);
    static bool is_standardized(const SignalDescriptor& signal);
    static SignalDescriptor standardize_waveform(SignalDescriptor parameter, double frequency, const SamplingOptions& options = {});
    static Waveform reconstruct_signal(Harmonics harmonics, double frequency, const SamplingOptions& options = {});
    // ABT #1330: whether a processed description defines a waveform on its own. A signal given only
    // by its processed parameters (label, peakToPeak, offset, dutyCycle...) is rebuilt with
    // create_waveform, which reads the duty cycle for every non-sinusoidal label and the dead time
    // for the *_WITH_DEADTIME ones; CUSTOM and RECTANGULAR_DCM have no parametric form at all.
    // Throws naming what is missing (`what` says which signal), never assumes a value.
    static void throw_if_processed_cannot_define_waveform(const ProcessedWaveform& processed, const std::string& what);
    static SignalDescriptor prune_harmonics(SignalDescriptor signalDescriptor, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex=std::nullopt);
    static OperatingPointExcitation prune_harmonics(OperatingPointExcitation excitation, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex=std::nullopt);
    // Largest net volt-second imbalance over one period, as a fraction of the AC flux-linkage
    // swing, that a voltage may carry and still be integrated into a magnetizing current (ABT #1585).
    // A periodic steady-state winding voltage has zero net volt-seconds; what remains in a simulated
    // or measured waveform is sampling error (at most 0.12 of the swing on the multi-winding and
    // switching-frequency single-winding cases of the Henry corpus, 2026-10-02). The integral of an
    // unbalanced voltage drifts by the imbalance every period, so above this bound the integrated
    // current describes the drift, not the magnetizing current: the line-cycle PFC inductor
    // voltages that motivated it carried 16-46 times their swing and gave kA peaks.
    static constexpr double maximumVoltSecondImbalance = 0.25;
    // ABT #2112: an AC flux-linkage swing (or a mean) no larger than this fraction of the voltage's
    // scale (its peak magnitude, times the period for a swing) is floating-point residue, not a swing:
    // integrating a constant leaves ~1e-15 of |v| T (3.6e-15 for the 0 V - R * 170 A of the corpus'
    // dl__EPC_6x3mm), and a net stated as a multiple of it ("275106406767454 times its AC swing of
    // 1.5e-16 V*s") is no ratio at all. Such a voltage is a constant.
    static constexpr double negligibleVoltSecondFraction = 1e-9;
    // The volt-second balance of a sampled voltage over its period (ABT #1855): its mean, the net
    // volt-seconds that mean leaves per period, the AC flux-linkage swing of the rest, and the net
    // as a fraction of that swing. A constant voltage has no swing: acSwing 0 (a swing within
    // negligibleVoltSecondFraction of the scale counts as none) and the fraction is infinite when its
    // mean is not negligible, 0 when it is. `voltageScale` (V) is the magnitude the swing and the mean
    // are judged negligible against: the voltage's own peak magnitude when nullopt; a voltage computed
    // as a difference of larger ones (v - R i) passes the larger peak, since its rounding comes from
    // them. It throws when `voltageScale` is not a finite value >= 0.
    struct VoltSecondBalance {
        double meanVoltage;
        double period;
        double netVoltSeconds;
        double acSwing;
        double imbalance;
    };
    static VoltSecondBalance calculate_volt_second_balance(const Waveform& voltageSampledWaveform, const std::string& context,
                                                           std::optional<double> voltageScale = std::nullopt);
    // The per-topic imbalance check (ABT #1855), shared by check_volt_second_balance and by
    // a result analysis: the message when the voltage's net volt-seconds over its period exceed
    // maximumVoltSecondImbalance of its AC flux-linkage swing (or it is a non-zero constant, stated as
    // that constant: never as a ratio against no swing), nullopt when it is balanced. `context` names
    // the operating point and winding for the message.
    static std::optional<std::string> describe_volt_second_imbalance(const Waveform& voltageSampledWaveform, const std::string& context);
    static std::optional<std::string> describe_volt_second_imbalance(const VoltSecondBalance& balance, const std::string& context);
    // Throws InvalidInputException with describe_volt_second_imbalance's message when the voltage is
    // not balanced. Since ABT #1855 only the calculation of an induced current asked for that voltage
    // (calculate_magnetizing_current of an excitation, the bindings' calculate_induced_current) and
    // the advisers' up-front input check refuse it; loading, autocompleting and simulating a design
    // integrate the voltage's balanced part and ResultsAnalyzer reports the imbalance.
    static void check_volt_second_balance(const Waveform& voltageSampledWaveform, const std::string& context);
    // ABT #2002: a winding's terminal voltage is its own resistive drop plus what moves the flux,
    // v(t) = R_dc i(t) + N dPhi/dt. A DC current through the winding's resistance gives the voltage a
    // mean that is not flux drift, so the volt-second balance finding judges the voltage with that
    // drop taken out. A magnetizing current is derived from the voltage as given, which MKF treats as
    // the induced voltage (converter models and the web give ideal voltages). `remove_resistive_drop`
    // returns the excitation with its voltage replaced by v(t) - R_dc i(t), exact on the knots of
    // both waveforms, over one period (the voltage's own sampled axis, or [t0, t0 + T]); it throws when
    // the excitation has no voltage or no current, or `dcResistance` is not a finite value >= 0.
    static OperatingPointExcitation remove_resistive_drop(const OperatingPointExcitation& excitation, double dcResistance, const SamplingOptions& options = {});
    /**
     * @brief Peak flux linkage of one period of the voltage waveform.
     *
     * Returns (max − min)/2 of the running ∫(V − ⟨V⟩) dt over one period:
     * the peak of the flux linkage about its mean, NOT its peak-to-peak
     * (a sine of amplitude V_pk gives V_pk/ω, as the fallback). This is the V·s
     * quantity that pairs with Faraday's law (`B_peak = V·s / (N · A_e)`)
     * for non-sinusoidal voltages — DAB squares, CLLLC trapezoids,
     * push-pull rectangulars, etc. — where the sinusoidal V_peak/ω
     * shortcut underestimates B_peak by ~36 %.
     *
     * Fallback: if the operating point doesn't carry a sampled voltage
     * waveform but has a processed peak + frequency, return V_peak/ω
     * (the sinusoidal estimate). Returns 0 if neither is available.
     *
     * Iterates over ALL operating points and ALL excitations (or the
     * single OP / primary excitation overload below), returning the
     * worst-case excursion.
     */
    static double calculate_max_volt_seconds(const OperatingPointExcitation& excitation);
    static double calculate_instantaneous_power(OperatingPointExcitation excitation, const SamplingOptions& options = {});
    static void scale_time_to_frequency(OperatingPointExcitation& excitation, double newFrequency, bool cleanFrequencyDependentFields=false, bool processSignals=false, bool useCurrentAsBase=true, const SamplingOptions& options = {});
    static Waveform scale_time_to_frequency(Waveform waveform, double newFrequency);
    // A record needs at least this many complete reversal cycles, none of them longer than this
    // many-th part of the record, to be taken as repeated switching cycles (ABT #1636): a line-cycle
    // record. A periodic excitation is one period of its frequency: one loop, or a few reversals
    // (ringing, multi-level or burst waveforms, Gibbs ripple of a reconstructed step), at least one of
    // which spans a large part of the period.
    static constexpr size_t minimumSwitchingCyclesInRecord = 16;
    // Valleys of a record, found with a hysteresis of `noise`. Plateaus keep their first sample.
    static std::vector<size_t> find_valleys(const std::vector<double>& data, double noise);
    // The valleys that bound a record's switching cycles, or nothing when the record is not a record
    // of repeated switching cycles by the definition above.
    static std::optional<std::vector<size_t>> find_switching_cycle_valleys(const std::vector<double>& time, const std::vector<double>& data);
    // The valleys of a line-cycle record made to bound one switching period each (ABT #2522, Alf 2026-11-27), from
    // find_switching_cycle_valleys: near a line zero crossing the record shows (a) cycles in which the line outran the
    // ripple, so the flux did not reverse and one "cycle" spans k periods, and (b) a reversal far smaller than the
    // ripple (the modulation changing polarity), which closes a "cycle" of a few samples. Each cycle's yardstick is the
    // median duration of the found cycles around it (4 on each side, itself excluded), taken once. A cycle shorter than
    // half its yardstick loses the less prominent of its two valleys (prominence: the smaller of the fall into the valley
    // and the rise out of it); a cycle k = round(duration / yardstick) >= 2 times as long is cut into k cycles at the
    // samples nearest to equal times. A variable-frequency record (CRM) whose cycles change smoothly is left as it is.
    static std::vector<size_t> regularize_switching_cycle_valleys(const std::vector<double>& time, const std::vector<double>& data, std::vector<size_t> valleys);
    // The envelope a record of switching cycles rides on, one value per cycle (valleys from
    // find_switching_cycle_valleys): the record's time average over the cycles centred on each one. The core
    // losses price it as the line-frequency loop (ABT #1636) and the magnetizing inductance reads its peak as
    // the record's DC-bias point (ABT #2394).
    static std::vector<double> calculate_switching_cycles_envelope(const std::vector<double>& time, const std::vector<double>& data,
                                                                   const std::vector<size_t>& valleys);
    static double get_switching_frequency(const OperatingPointExcitation& excitation);
    // The current and the voltage of an excitation resampled to a power of 2 when they have another number of samples; the
    // harmonics and processed data of a resampled current are recomputed.
    static void make_waveform_size_power_of_two(OperatingPointExcitation& excitation, double frequency, const SamplingOptions& options = {});
    // The harmonics (never the DC) whose amplitude x sqrt(f) is at least harmonicAmplitudeThreshold times that of
    // mainHarmonicIndex, or of the largest one when it is not given.
    static std::vector<size_t> get_main_harmonic_indexes(const Harmonics& harmonics, double harmonicAmplitudeThreshold,
                                                         std::optional<size_t> mainHarmonicIndex = std::nullopt);

  private:
    using Helpers = SignalsHelpers<Types>;
    friend struct SignalsHelpers<Types>;
};

} // namespace fourier
