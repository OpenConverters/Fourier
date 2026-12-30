#pragma once

#include <exception>
#include <string>
#include <utility>

namespace fourier {

// Why Fourier refused an input. Callers decide on this, never on the message.
enum class ErrorCode {
    MISSING_DATA,                          // the signal lacks the field the function reads
    INVALID_INPUT,                         // the input is there but cannot be read as asked
    CALCULATION_DIVERGED,                  // an internal iteration did not converge
    CALCULATION_INVALID_RESULT,            // an intermediate result cannot be continued from
    HARMONICS_NONE_AT_OR_ABOVE_FREQUENCY,  // no harmonic counts at or above the frequency asked for
};

// Not a std::runtime_error: a solver that catches those for its own failed steps must not swallow a refused input.
class Error : public std::exception {
  public:
    Error(ErrorCode code, std::string message) : _code(code), _message(std::move(message)) {}
    ErrorCode code() const noexcept { return _code; }
    const char* what() const noexcept override { return _message.c_str(); }

  private:
    ErrorCode _code;
    std::string _message;
};

} // namespace fourier
