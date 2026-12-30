#pragma once

#include <PEAS.hpp>

#include <fourier/Signals.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

FOURIER_PEAS_TYPES(TestTypes, PEAS)
extern template class fourier::Signals<TestTypes>;

using namespace PEAS;
using Signals = fourier::Signals<TestTypes>;
constexpr double kPi = 3.14159265358979323846;
