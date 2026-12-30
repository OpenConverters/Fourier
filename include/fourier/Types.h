// The set of C++ types fourier::Signals works on: a project's own classes, generated from the PEAS schemas.
//
//     #include <MAS.hpp>
//     #include <fourier/Types.h>
//     FOURIER_PEAS_TYPES(MyTypes, MAS)          // at global scope; declares struct MyTypes over MAS::Waveform, ...
//
// A project that has its own exceptions derives from it and declares its own `fail`:
//
//     struct MyTypes : MyPeasTypes {
//         [[noreturn]] static void fail(fourier::ErrorCode code, const std::string& message);
//     };
#pragma once

#include "fourier/Error.h"

#include <optional>
#include <string>
#include <vector>

// quicktype returns every std::optional member BY VALUE, so each presence test or read of an optional waveform copies it
// (a 16k-sample Waveform is ~128 KB per call). The generated header is never edited; the private members are read in place
// through a pointer to the member that an explicit instantiation is allowed to name:
//
//     [temp.explicit]/12: "The usual access checking rules do not apply to names in a declaration of an explicit
//     instantiation."
//
// It only reads; it changes no class, layout or copy.
#define FOURIER_OPTIONAL_REF(Name, Namespace, Class, member, ...)                                                     \
    namespace fourier_access_##Name {                                                                                 \
    struct Class##_##member##_tag {                                                                                   \
        using pointer = __VA_ARGS__ Namespace::Class::*;                                                              \
        friend pointer fourier_member(Class##_##member##_tag);                                                        \
    };                                                                                                                \
    template <Class##_##member##_tag::pointer Member>                                                                 \
    struct Class##_##member##_rob {                                                                                   \
        friend Class##_##member##_tag::pointer fourier_member(Class##_##member##_tag) { return Member; }              \
    };                                                                                                                \
    template struct Class##_##member##_rob<&Namespace::Class::member>;                                                \
    }

#define FOURIER_OPTIONAL_READ(Name, Namespace, Class, member, ...)                                                    \
    static const __VA_ARGS__& member##_ref(const Namespace::Class& object) {                                          \
        return object.*fourier_member(fourier_access_##Name::Class##_##member##_tag{});                               \
    }

#define FOURIER_FOR_EACH_OPTIONAL(X, Name, Namespace)                                                                 \
    X(Name, Namespace, Waveform, time, std::optional<std::vector<double>>)                                            \
    X(Name, Namespace, SignalDescriptor, waveform, std::optional<Namespace::Waveform>)                                \
    X(Name, Namespace, SignalDescriptor, harmonics, std::optional<Namespace::Harmonics>)                              \
    X(Name, Namespace, SignalDescriptor, processed, std::optional<Namespace::ProcessedWaveform>)                      \
    X(Name, Namespace, OperatingPointExcitation, current, std::optional<Namespace::SignalDescriptor>)                 \
    X(Name, Namespace, OperatingPointExcitation, voltage, std::optional<Namespace::SignalDescriptor>)                 \
    X(Name, Namespace, OperatingPointExcitation, magnetizing_current, std::optional<Namespace::SignalDescriptor>)

#define FOURIER_PEAS_TYPES(Name, Namespace)                                                                           \
    FOURIER_FOR_EACH_OPTIONAL(FOURIER_OPTIONAL_REF, Name, Namespace)                                                  \
    struct Name {                                                                                                     \
        using Waveform = Namespace::Waveform;                                                                         \
        using ProcessedWaveform = Namespace::ProcessedWaveform;                                                       \
        using Harmonics = Namespace::Harmonics;                                                                       \
        using SignalDescriptor = Namespace::SignalDescriptor;                                                         \
        using OperatingPointExcitation = Namespace::OperatingPointExcitation;                                         \
        using WaveformLabel = Namespace::WaveformLabel;                                                               \
        FOURIER_FOR_EACH_OPTIONAL(FOURIER_OPTIONAL_READ, Name, Namespace)                                             \
        /* The label as the schema spells it. */                                                                      \
        static std::string label_name(WaveformLabel label) {                                                          \
            nlohmann::json labelJson;                                                                                 \
            to_json(labelJson, label);                                                                                \
            return labelJson.get<std::string>();                                                                      \
        }                                                                                                             \
        [[noreturn]] static void fail(fourier::ErrorCode code, const std::string& message) {                          \
            throw fourier::Error(code, message);                                                                      \
        }                                                                                                             \
    };
