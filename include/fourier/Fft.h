#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <vector>

namespace fourier {

inline constexpr double kFftPi = 3.141592653589793238462643383279502884;

// Forward transform, e^{-2 pi j k n / N}, not scaled. The size must be a power of 2.
// Cooley-Tukey FFT (in-place, breadth-first, decimation-in-frequency)
// from https://rosettacode.org/wiki/Fast_Fourier_transform#C++
inline void fft(std::vector<std::complex<double>>& x) {
    // DFT. Every stage's twiddles 1, phi, phi^2, ... come from the running product the algorithm defines them by; they depend
    // on the size alone, so this thread keeps those of the last size. With them in a table each stage walks its blocks one
    // after the other, in unit stride: the butterflies of a stage are independent, so the order changes no value, and
    // walking every block once per twiddle missed the cache on every butterfly of a long record.
    const unsigned int N = x.size();
    thread_local std::vector<std::complex<double>> twiddles;  // stage after stage: N/2, N/4, ..., 1 of them
    thread_local unsigned int twiddlesSize = 0;
    if (twiddlesSize != N) {
        twiddlesSize = 0;
        twiddles.clear();
        twiddles.reserve(N);
        double thetaT = kFftPi / N;
        std::complex<double> phiT = std::complex<double>(cos(thetaT), -sin(thetaT));
        for (unsigned int k = N >> 1; k > 0; k >>= 1) {
            phiT = phiT * phiT;
            std::complex<double> T = 1.0;
            for (unsigned int l = 0; l < k; l++) {
                twiddles.push_back(T);
                T *= phiT;
            }
        }
        twiddlesSize = N;
    }
    auto stages = [&](auto product) {
        const std::complex<double>* stageTwiddles = twiddles.data();
        for (unsigned int k = N >> 1; k > 0; k >>= 1) {
            for (unsigned int block = 0; block < N; block += 2 * k) {
                std::complex<double>* upper = x.data() + block;
                std::complex<double>* lower = upper + k;
                for (unsigned int l = 0; l < k; l++) {
                    std::complex<double> t = upper[l] - lower[l];
                    upper[l] += lower[l];
                    lower[l] = product(t, stageTwiddles[l]);
                }
            }
            stageTwiddles += k;
        }
    };
    // std::complex's product tests its result for NaN, to repair the products of infinities, which keeps the compiler from
    // vectorising the loop. Samples this small sum to nothing near an infinity whatever the size: the same product without
    // the test, its terms in this order (contracted into fused multiply-adds, another order rounds differently).
    const bool noOverflow = std::all_of(x.begin(), x.end(), [](const std::complex<double>& sample) {
        return std::fabs(sample.real()) <= 1e290 && std::fabs(sample.imag()) <= 1e290;
    });
    if (noOverflow) {
        stages([](const std::complex<double>& t, const std::complex<double>& T) {
            return std::complex<double>(t.real() * T.real() - t.imag() * T.imag(), t.real() * T.imag() + t.imag() * T.real());
        });
    }
    else {
        stages([](const std::complex<double>& t, const std::complex<double>& T) { return t * T; });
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

// Inverse transform (in-place), scaled by 1/N. The size must be a power of 2.
inline void ifft(std::vector<std::complex<double>>& x) {
    for (size_t i = 0; i < x.size(); i++) {
        x[i] = std::conj(x[i]);
    }
    fft(x);
    for (size_t i = 0; i < x.size(); i++) {
        x[i] = std::conj(x[i]);
    }
    for (size_t i = 0; i < x.size(); i++) {
        x[i] /= x.size();
    }
}

}  // namespace fourier
