# Compare the computation of response between Seis.jl,
# SAC and Obspy

using DSP: unwrap
using Seis: CoefficientsResponse, PolesZerosResponse, frequency_response
import Plots
import PyCall
import StationXML

Inv = PyCall.pyimport("obspy.signal.invsim")
Signal = PyCall.pyimport("scipy.signal")

"""
Test different version of frequency_response for poles and zeros
"""
function frequency_response2(zeros, poles, scale, f)
    Z = zeros
    P = poles

    cf = 2π*im*f
    γ = zero(f)
    n = scale*one(complex(f))
    d = zero(complex(f))
    ϵ = eps(f)^2

    for z in Z
        n *= cf - z
    end
    for p in P
        d = conj(cf - p)
        n *= d
        n /= max(ϵ, abs2(d))
    end
    g = abs2(n)
    if g > γ
        γ = g
    end
    n
end
frequency_response2(paz::PolesZerosResponse, f) =
    frequency_response2(paz.zeros, paz.poles, paz.gain, f)

_amp_phase(resp) = abs.(resp), angle.(resp)

function _amp_phase(paz::PolesZerosResponse, freqs)
    resp = frequency_response.(paz, freqs)
    _amp_phase(resp)
end

function bode_plot!(p, paz::PolesZerosResponse, freqs; label="", line=1)
    amp, phase = _amp_phase(paz, freqs)
    Plots.plot!(p[1], freqs, amp; label=label, line)
    Plots.plot!(p[2], freqs, phase; label=label, line)
    p
end

function bode_plot!(p, freqs, resp; label="", line=1)
    amp, phase = _amp_phase(resp)
    Plots.plot!(p[1], freqs, amp; label=label, line)
    Plots.plot!(p[2], freqs, phase; label=label, line)
    p
end   

function bode_plot(paz::PolesZerosResponse, freqs; label="", line=1, size=(600,700))
    amp, phase = _amp_phase(paz, freqs)
    xlim = (iszero(first(freqs)) ? freqs[begin+1] : first(freqs), freqs[end])
    p = Plots.plot(
        Plots.plot(ylabel="Amplitude", xticks=nothing, xlim=xlim,
            yaxis=:log10, legend=:bottomright),
        Plots.plot(xlabel="Frequency / Hz", ylabel="Phase", xlim=xlim, legend=false),
        xaxis=:log10, layout=(2,1), framestyle=:box, fontfamily="Helvetica",
        grid=false, size=size
    )
    bode_plot!(p, paz, freqs; label, line)
end


paz_igu16 = PolesZerosResponse(
    [-22.211059 + 22.217768im, -22.211059 - 22.217768im],
    2,
    76.7
)

paz_flat = PolesZerosResponse(ComplexF64[2/(1 - 1im)], ComplexF64[1 + 1im], 1.0)

JSA_file = joinpath(dirname(pathof(StationXML)), "..", "test", "data", "JSA.xml")
paz_JSA = let sxml = StationXML.read(JSA_file),
        cha = sxml.network[1].station[1].channel[1]
    poles_zeros = cha.response.stage[1].poles_zeros
    poles = [complex(pole.real.value, pole.imaginary.value) for pole in poles_zeros.pole]
    zeros = [complex(zero.real.value, zero.imaginary.value) for zero in poles_zeros.zero]
    gain = prod(x -> x.stage_gain.value, cha.response.stage[1:1])
    normalization = cha.response.stage[1].poles_zeros.normalization_factor
    gain = gain*normalization
    PolesZerosResponse(poles, zeros, gain)
end

function compare_responses(paz, nyquist=25;
        freqs=10 .^ (-3:0.01:log10(nyquist)),
        obspy=true,
        scipy=true,
        seis=true
    )
    # Seis response
    resp = frequency_response.(paz, freqs)
    resp2 = frequency_response2.(paz, freqs)

    # Scipy response
    freqs_py, resp_py = let p = paz, f = freqs
        fs, resp = Signal.freqs_zpk(p.zeros, p.poles, p.gain, 2π.*f)
        fs./2π, resp
    end

    # Obspy response
    resp_obspy, freqs_obspy = let p = paz, f = freqs
        delta = 1/2maximum(f)
        nfft = 2*length(f)
        Inv.paz_to_freq_resp(p.poles, p.zeros, p.gain,
            delta, nfft, freq=true)
    end

    p = bode_plot(paz, freqs, label="Seis", line=6, size=(500,600))
    if seis
        bode_plot!(p, freqs, resp2, label="Seis 2", line=(4,:dash))
    end
    if scipy
        bode_plot!(p, freqs_py, resp_py, label="Scipy", line=(3, :dot))
    end
    if obspy
        bode_plot!(p, freqs_obspy, resp_obspy, label="Obspy", line=(2,:dash))
    end
    Plots.ylims!(p[1], 1e-4, 5*maximum(abs, resp))
    p
end

compare_responses(paz_igu16)
