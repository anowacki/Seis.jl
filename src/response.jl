"""
    AbstractResponseStage

Abstract supertype of all response types, which describe the
transfer function between different stages in the recording of
a signal using a seismometer.  For example, a response may
represent the phase and amplitude shift between the ground
motion and the raw electrical signal internal to an instrument,
or how an antialiasing filter is then applied to that signal
before being digitised.
"""
abstract type AbstractResponseStage end

# `AbstractResponseStage`s are not expected to be iterable
Base.broadcastable(x::AbstractResponseStage) = Ref(x)

"""
    PolesZerosResponse{T} <: AbstractResponseStage

Type of instrument response which can be represented by a set
of complex poles and zeros, plus a real gain.

The transfer function ``H(\\omega)`` is given by

```math
H(\\omega) = G \\prod_{j=1}^M (i\\omega - z_j) / \\prod_{k=1}^N (i\\omega - p_k)``
```

where ``\\omega`` is the angular frequency in radians per second,
``z_j`` is the ``j``th zero, ``p_k`` is the ``k``th pole, and there
are ``M`` zeros and ``N`` poles.  ``G`` is the scalar gain factor
and ``i`` is the imaginary unit.

!!! note
    StationXML and SEED allow for poles and zeros to be in either
    Hz or radians/second.  `PolesZerosResponse`s are always in
    radians/second in Seis.jl.

# Accessible fields
The following fields are part of the public API for `PolesZerosResponse`
and should be accessed directly if need be:
- `poles::Vector{Complex{T}}`: Vector of complex poles.  May be empty.
- `zeros::Vector{Complex{T}}`: Vector of complex zeros.  May be empty.
- `gain::T`: Real gain of system.

---

    PolesZerosResponse(poles, zeros, gain)
    PolesZerosResponse(; poles, zeros, gain)

Construct a `PolesZerosResponse` from a set of `poles`, `zeros`
and a `gain`.  In the second form, keyword arguments may be used but
all must be present.

---

    PolesZerosResponse{T}(poles, zeros, gain) -> ::PolesZerosResponse{T}

Construct a `PolesZerosResponse` with element type `T`.  In the other
forms, the element type is inferred from the arguments
"""
struct PolesZerosResponse{T<:Real} <: AbstractResponseStage
    poles::Vector{Complex{T}}
    zeros::Vector{Complex{T}}
    gain::T
end

function PolesZerosResponse(poles, zeros, gain)
    T = float(promote_type(real(eltype(poles)), real(eltype(zeros)), typeof(gain)))
    PolesZerosResponse{T}(poles, zeros, gain)
end    
PolesZerosResponse(; poles, zeros, gain) = PolesZerosResponse(poles, zeros, gain)

"""
    PolesZerosResponse(poles, nzeros::Integer, gain)

Constract a `PolesZerosResponse` when there are `nzeros` zeros
which are on the origin of the complex plane; i.e., they are
actually 0.
"""
function PolesZerosResponse(poles, nzeros::Integer, gain)
    zeros = Base.zeros(eltype(poles), nzeros)
    PolesZerosResponse(poles, zeros, gain)
end

Base.:(==)(a::PolesZerosResponse, b::PolesZerosResponse) =
    a.poles == b.poles && a.zeros == b.zeros && a.gain == b.gain

function Base.show(io::IO, ::MIME"text/plain", paz::PolesZerosResponse{T}) where T
    println(io, "PolesZerosResponse{$T}:")
    println(io, "  poles: $(length(paz.poles)): $(paz.poles)")
    println(io, "  zeros: $(length(paz.zeros)): $(paz.zeros)")
    print(io, "   gain: $(paz.gain)")
end

"""
    frequency_response(response::AbstractResponseStage, frequency) -> resp::Complex

Compute the transfer function of the `response` at `frequency` Hz.
The returned value `resp` is complex; to find the response amplitude,
do `abs(resp)`, and to find the phase response do `angle(resp)`.

# Example
Find the amplitude and phase (radians) response of a SmartSolo IGU16-HR
geophone at 100 Hz:
```
julia> paz = PolesZerosResponse([-22.211059 + 22.217768im, -22.211059 - 22.217768im], 2, 76.7)
PolesZerosResponse{Float64}:
  poles: 2: ComplexF64[-22.211059 + 22.217768im, -22.211059 - 22.217768im]
  zeros: 2: ComplexF64[0.0 + 0.0im, 0.0 + 0.0im]
   gain: 76.7

julia> resp = frequency_response(paz, 100)
76.50788737312263 + 5.422664037871814im

julia> amp, phase = abs(resp), angle(resp)
(76.69981822381358, 0.07075886038970215)
```
"""
function frequency_response(paz::PolesZerosResponse{T}, frequency) where T
    ω = T(2*frequency)*π
    iω = im*ω
    response = paz.gain*prod(z -> iω - z, paz.zeros; init=one(iω)) /
                        prod(p -> iω - p, paz.poles; init=one(iω))
    response
end

"""
    FrequencyAmplitudePhase{T} <: AbstractResponseStage

Response type representing the response of a system as a set of
observed or predicted amplitudes and phases at each of a set of
frequencies.

Frequencies are in Hz and must be sorted into ascending order.

When evaluating the response of a `FrequencyAmplitudePhase` object
outside of the range of `frequencies`, the lowest or highest response
values are used for frequencies respectively below or above the
range available.  (See [`frequency_response`](@ref).)

# Accessible fields
The following fields are part of the public API for `FrequencyAmplitudePhase`
and should be accessed directly if need be:
- `frequencies::Vector{T}`: Vector of frequencies in Hz.
- `amplitudes::Vector{T}`: Vector of amplitudes at each frequency.
- `phases::Vector{T}`: Vector of phase in ° at each frequency.

---

    FrequencyAmplitudePhase(frequencies, amplitudes, phases)
    FrequencyAmplitudePhase(; frequencies, amplitudes, phases)

Construct a `FrequencyAmplitudePhase` object from a set of `amplitudes`
and `phases` (in °) evaluated at each of a set of `frequencies` in Hz.
`frequencies` must be in ascending order and have the same length as the
other arguments.

In the second form keyword arguments can be used, but all must be present
"""
struct FrequencyAmplitudePhase{T <: Real} <: AbstractResponseStage
    frequencies::Vector{T}
    amplitudes::Vector{T}
    phases::Vector{T}

    function FrequencyAmplitudePhase{T}(frequencies, amplitudes, phases) where T
        if !(length(frequencies) == length(amplitudes) == length(phases))
            throw(ArgumentError(
                "frequencies, amplitudes and phases must all be the same length"))
        elseif !issorted(frequencies)
            throw(ArgumentError("frequencies must be in ascending order"))
        elseif !all(>=(0), frequencies)
            throw(ArgumentError("frequencies must all be positive"))
        elseif !all(>=(0), amplitudes)
            # There shouldn't be any negative amplitudes, but there may be 0.
            # The former will not work at all if using log10 interpolation
            # in `frequency_response`; the latter may work.
            @warn("Negative or zero amplitudes provided to FrequencyAmplitudePhase " *
                "constructor, which may cause problems.  Consider converting to " *
                "absolute values and shifting the phase instead")
        end

        new{T}(frequencies, amplitudes, phases)
    end

    function FrequencyAmplitudePhase(frequencies, amplitudes, phases)
        T = promote_type(eltype(frequencies), eltype(amplitudes), eltype(phases))
        FrequencyAmplitudePhase{T}(frequencies, amplitudes, phases)
    end
end

FrequencyAmplitudePhase(; frequencies, amplitudes, phases) =
    FrequencyAmplitudePhase(frequencies, amplitudes, phases)

function Base.:(==)(a::FrequencyAmplitudePhase, b::FrequencyAmplitudePhase)
    a.frequencies == b.frequencies && a.amplitudes == b.amplitudes &&
        a.phases == b.phases
end

function Base.show(io::IO, ::MIME"text/plain", fap::FrequencyAmplitudePhase{T}) where T
    println(io, "FrequencyAmplitudePhase{$T}:")
    println(io, "  frequencies: $(length(fap.frequencies)): $(fap.frequencies)")
    println(io, "  amplitudes: $(length(fap.amplitudes)): $(fap.amplitudes)")
    print(io, "  phases: $(length(fap.phases)): $(fap.phases)")
end

"""
    frequency_response(fap::FrequencyAmplitudePhase, frequency; interpolation=:linear)

Compute the response of a [`FrequencyAmplitudePhase`](@ref) response at
`frequency` Hz by linearly interpolating between adjacent elements in `fap`.
Amplitudes and phases are interpolated separately.  If two successive
points are 180° apart in phase, it is not defined how the phase is interpolated
between these points (i.e., whether clockwise or anticlockwise with frequency).

By default, linear interpolation is performed between adjacent points for both
amplitude and phase.  However if `interpolation` is `:log10`, then log-log
interpolation is performed for amplitudes.  (Phases are always interpolated
linearly.)

Note in this case that if `frequency` is below the smallest measured response
frequency in `fap`, the function returns the response at that value; and
likewise for frequencies above the maximum frequency stored in `fap`.

# Example
```
julia> fap = FrequencyAmplitudePhase([1, 100, 1000], [0.1, 10, 1000], [350, 10, 30]);

julia> frequency_response(fap, 10)

julia> frequency_response(fap, 10; interpolation=:log10)
```
"""
function frequency_response(fap::FrequencyAmplitudePhase{T}, frequency; interpolation=:linear) where T
    ind1 = searchsortedlast(fap.frequencies, frequency)

    amp, phase = if ind1 < firstindex(fap.frequencies)
        fap.amplitudes[begin], fap.phases[begin]
    elseif ind1 == lastindex(fap.frequencies)
        fap.amplitudes[end], fap.phases[end]
    else
        ind2 = ind1 + 1
        f1 = fap.frequencies[ind1]
        f2 = fap.frequencies[ind2]
        scale = (frequency - f1)/(f2 - f1)

        a1 = fap.amplitudes[ind1]
        a2 = fap.amplitudes[ind2]

        # Choice of linear-linear or log-log amplitude interpolation
        _amp = if interpolation === :linear
            a1 + (a2 - a1)*scale
        elseif interpolation === :log10
            _log10_interpolation(f1, f2, a1, a2, frequency)
        end

        # Linear phase interpolation
        p1 = fap.phases[ind1]
        p2 = fap.phases[ind2]
        Δp = angle_difference(p1, p2)
        _phase = p1 + Δp*scale

        _amp, _phase
    end

    amp*(cosd(phase) + im*sind(mod(phase, 360)))
end

"""
    _log10_interpolation(x1, x2, y1, y2, x) -> y

For values of the independent variable `x`, interpolate the value of `y`
between values `x1` and `x2` where `x1 <= x <= x2`, and where `y1` and `y2`
are the values of the interpolated function at `x1` and `x2`, respectively.
Crucially, perform this interpolation linearly in log-log space.  That is,
linearly interpolate between the log-values of ``x`` and ``y`.
"""
function _log10_interpolation(x1, x2, y1, y2, x)
    Δx = log10(x2/x1)
    Δy = log10(y2/y1)
    scale = log10(x/x1)/Δx
    y = log10(y1) + scale*Δy
    10^y
end

"""
    CoefficientsResponse{T} <: AbstractResponseStage

Response type defined by a set of numerators and denominators.  This may be
an analogue or digital filter.  If this represents a finite impulse response
(FIR) digital filter, then no denominators are present.
"""
struct CoefficientsResponse{T} <: AbstractResponseStage
    numerators::Vector{T}
    denominators::Vector{T}
end

function Base.show(io::IO, ::MIME"text/plain", coef::CoefficientsResponse{T}) where T
    println(io, "CoefficientsResponse{$T}:")
    println(io, "  numerators: $(length(coef.numerators)): $(coef.numerators)")
    print(io, "  denominators: $(length(coef.denominators)): $(coef.denominators)")
end

"""
    frequency_response(coef::CoefficientsResponse, frequency; delta=nothing)

Calculate the response of a [`CoefficientsResponse`](@ref) at `frequency`,
either in radians/sample (if `delta` is not given), or in Hz (if `delta` is
provided).

Because `coef` is a digital response, by default `frequency` is assumed to
be given in radians/sample.  If instead the sampling interval `delta` s is
given, then instead `frequency` is assumed to be in Hz.

If there are no denominators in `coef`, and only `numerators`, then `coef`
is taken to be a finite-impule response filter.  In this case the response
is given by

``H(\\omega) = \\sum_{n=0}^N b_n \\left( e^{i \\omega} \\right)^{-n}``

where ``b_n`` are the ``N+1`` `numerators`.
"""
function frequency_response(coef::CoefficientsResponse{T}, frequency; delta=nothing) where T
    ω = if delta !== nothing
        frequency./(2π*delta)
    else
        frequency
    end

    if isempty(coef.denominators)
        _fir_frequency_response.(Ref(coef.numerators), ω)
    else
        @warn "Frequency response of CoefficientsResponse has not been tested"
        resp = DSP.PolynomialRatio(coef.numerators, coef.denominators)
        DSP.freqresp(resp, ω)
    end
end

"Union containing all response stage types"
const ResponseTypes{T} = Union{
    PolesZerosResponse{T},
    FrequencyAmplitudePhase{T},
    # CoefficientsResponse{T}
}

# Set of internal Symbols representing different response units
"Metres"
const UNITS_M = :m
"Metres per second"
const UNITS_M_S = :m_s
"Metres per second squared"
const UNITS_M_S2 = :m_s2
"Per second"
const UNITS__S = :_s
"Volts"
const UNITS_V = :V
"Pascals"
const UNITS_PA = :Pa
"Digital counts"
const UNITS_COUNTS = :counts

"""
    ResponseStage{T}

A single response stage forming part of a sequence of response stages used
by a recording instrument.  For example, an instrument's complete response
may be a combination of the physical system's response to ground motion,
then an internal gain, and a decimating antialiasing filter.

In each stage, a single response type (one of $ResponseTypes)
is associated with the input and output units, and a stage gain.  The total
response gain is the product of all the gains.
"""
struct ResponseStage{T}
    response::ResponseTypes{T}
    input_units::Symbol
    output_units::Symbol
    gain::T
end

# https://en.wikipedia.org/wiki/Finite_impulse_response#Frequency_response
"""
    _fir_frequency_response(numerators, ω) -> response

Calculate the frequency response at an angular frequency `ω` in radians per
sample for a digital FIR filter with taps given by `numerators`.

This is given by the expression
``H(\\omega) = \\sum_{n=0}^N b_n \\left( e^{i \\omega} \\right)^{-n}``
where ``b_n`` are the ``N+1`` `numerators`.

To calculate the response at a real frequency `f` in Hz, convert
to `ω` with the expression `ω = 2π*f*delta`, where `delta` is the sampling
interval in s.
"""
function _fir_frequency_response(numerators, ω)
    exp_minus_iω = cis(-ω)
    sum(i -> numerators[begin+i]*exp_minus_iω^-i, 0:(length(numerators) - 1))
end
