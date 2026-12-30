#pragma once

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
    // DFT
    unsigned int N = x.size(), k = N, n;
    double thetaT = kFftPi / N;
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
