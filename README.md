# Fourier

The waveform and signal processing every power electronics tool needs, once.

- **Waveforms:** create them from a label (triangular, rectangular, flyback, sinusoidal, ...), sample, compress, and recognise
  their shape and duty cycle.
- **Harmonics:** the exact Fourier series of a piecewise-linear waveform, amplitude and phase from the same coefficients.
- **Processed data:** RMS, average, peaks, offset, THD, effective frequency.
- **Signals:** add, subtract, shift, scale, integrate and differentiate.
- **Excitations:** volt-second balance, power, resistive drop, moving to another frequency.
- **Records:** the switching cycles inside a line period, their rate and their envelope.

Header-only, C++17, no dependency beyond the C++ types your project generates from the
[PEAS](https://github.com/Power-Supply-Manufacturers-Association/PEAS) schemas. [MKF](https://github.com/OpenMagnetics/MKF)
and [Kirchhoff](https://github.com/OpenConverters/Kirchhoff) use it.

## Using it

Every project generates its own classes from the PEAS schemas (`MAS::Waveform`, `CAS::Waveform`, ...). Fourier works on
yours directly, without converting them:

```cpp
// MySignals.h
#include <MAS.hpp>
#include <fourier/Signals.h>

FOURIER_PEAS_TYPES(MyTypes, MAS)          // global scope: the namespace your types are in
using Signals = fourier::Signals<MyTypes>;
extern template class fourier::Signals<MyTypes>;

// MySignals.cpp, the one file that compiles it
#include "MySignals.h"
#include <fourier/Signals.ipp>
template class fourier::Signals<MyTypes>;
```

```cpp
auto current = Signals::create_waveform(MAS::WaveformLabel::TRIANGULAR, /*peakToPeak*/ 2, /*frequency*/ 100e3, /*duty*/ 0.4);
auto harmonics = Signals::calculate_harmonics_data(current, 100e3);
auto processed = Signals::calculate_processed_data(current, 100e3);
```

## Rules

- **Nothing magnetic in here.** Magnetizing current, flux, ampere-turns and turns ratios belong to MKF.
- **No settings and no defaults for missing data.** What a project configures is a parameter. An input that lacks what a
  function reads is refused with a `fourier::Error`, whose `code()` is what callers decide on. A project with its own exceptions
  derives from its types and declares its own `fail`. (Malformed waveforms, e.g. a time axis that spans no period, throw
  `std::invalid_argument`.)

## Tests

```bash
git submodule update --init
cmake -S . -B build -G Ninja && ninja -C build && ./build/fourier_tests
```

The tests' types are generated from the PEAS schemas, so [quicktype](https://quicktype.io) must be on the path.
