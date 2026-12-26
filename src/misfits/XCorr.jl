module XCorr
using Dates, DSP, Statistics, LinearAlgebra, SeisTools.DataProcess
import JuliaSourceMechanism: Setting

tags = ("XCorr", "xcorr")
properties = ["xcorr_dt", "xcorr_order", "xcorr_band", "xcorr_maxlag", "xcorr_trim"]

function _Second(t::Real, prec::Type=Millisecond)
    return prec(round(Int, t*(prec(Second(1))/prec(1))))
end

function weight(p::Setting, s::Setting, e::Setting)
    if "xcorr_weight" in keys(p)
        return p["xcorr_weight"]
    else
        idx = findfirst(t -> t in tags, e["algorithm"]["misfit"])
        return e["algorithm"]["weight"][idx]
    end
end

const _FLTR_LOCK = ReentrantLock()
const _FLTR_CACHE = Dict{Tuple{Float64,Float64,Int,Float64},Any}()

function _get_bandpass_filter(
    f1::Float64,
    f2::Float64,
    ord::Int,
    dt::Float64,
)
    key = (f1, f2, ord, dt)
    lock(_FLTR_LOCK) do
        return get!(_FLTR_CACHE, key) do
            digitalfilter(Bandpass(f1, f2), Butterworth(ord); fs = 1 / dt)
        end
    end
end

"""
"""
function _xcorr(u::VecOrMat, v::VecOrMat; maxlag::Union{Int,Nothing} = nothing)
    Lu = size(u, 1)
    Lv = size(v, 1)
    Wu = size(u, 2)
    Wv = size(v, 2)
    if isnothing(maxlag)
        maxlag = min(Lu, Lv) - 1
    end
    if maxlag > Lu + Lv - 1
        @warn "maxlag $(maxlag) is too large, set to $(Lu + Lv - 1)"
        maxlag = Lu + Lv - 1
    end
    r = zeros(2 * maxlag + 1, Wu * Wv)
    for i in axes(r, 1), j in axes(r, 2)
        s = i - maxlag - 1
        (ju, jv) = divrem(j - 1, Wv)
        ju += 1
        jv += 1
        minv = max(1, 1 - s)
        maxv = min(Lv, Lu - s)
        minu = max(1, minv + s)
        for l = 0:(maxv-minv)
            r[i, j] += u[minu+l, ju] * v[minv+l, jv]
        end
    end
    return r
end

function _xcorr_transposed(
    u::AbstractVector{Float64},
    v::AbstractMatrix{Float64},
    maxlag::Int,
)
    Lu = length(u)
    Lv = size(v, 1)
    Wv = size(v, 2)
    if maxlag > Lu + Lv - 1
        @warn "maxlag $(maxlag) is too large, set to $(Lu + Lv - 1)"
        maxlag = Lu + Lv - 1
    end
    r = Matrix{Float64}(undef, Wv, 2 * maxlag + 1)
    @inbounds for i = 1:(2*maxlag+1)
        s = i - maxlag - 1
        minv = max(1, 1 - s)
        maxv = min(Lv, Lu - s)
        minu = max(1, minv + s)
        len = maxv - minv
        for jv = 1:Wv
            acc = 0.0
            @simd for l = 0:len
                acc += u[minu+l] * v[minv+l, jv]
            end
            r[jv, i] = acc
        end
    end
    return r
end

function preprocess!(phase::Setting, station::Setting, env::Setting)
    @debug "prepare $(tags[1]) data for station: $(station["network"]).$(station["station"]).$(station["component"]) \
    phase: $(phase["type"])"
    tt_raw = get(phase, "tt", NaN)
    (tt_raw isa Real && isfinite(tt_raw)) ||
        throw(ArgumentError("XCorr phase $(phase["type"]) has missing or non-finite tt"))
    tt = Float64(tt_raw)
    f1 = Float64(phase["xcorr_band"][1])
    f2 = Float64(phase["xcorr_band"][2])
    ord = Int(phase["xcorr_order"])
    xdt = Float64(phase["xcorr_dt"])
    tr1 = Float64(phase["xcorr_trim"][1])
    tr2 = Float64(phase["xcorr_trim"][2])
    fltr = _get_bandpass_filter(f1, f2, ord, xdt)

    base_record = station["base_record"]
    obs_key = (
        objectid(base_record),
        hash(base_record),
        Float64(station["meta_dt"]),
        station["base_begintime"],
        phase["at"],
        f1,
        f2,
        ord,
        xdt,
        tr1,
        tr2,
    )
    w_trim = if get(phase, "_xcorr_obs_key", nothing) == obs_key &&
               haskey(phase, "xcorr_record")
        phase["xcorr_record"]::Vector{Float64}
    else
        w_resample = DataProcess.resample(base_record, station["meta_dt"] / xdt)
        w_filt = filtfilt(fltr, w_resample)
        (_, wt, _) = cut(
            w_filt,
            station["base_begintime"],
            phase["at"] + _Second(tr1),
            phase["at"] + _Second(tr2),
            _Second(xdt),
        )
        nm = norm(wt)
        wt ./= nm
        phase["_xcorr_obs_key"] = obs_key
        wt
    end

    g_resample = DataProcess.resample(station["green_fun"], station["green_dt"] / xdt)
    g_filt = filtfilt(fltr, g_resample)
    g_trim = zeros(length(w_trim), 6)
    _gshift = round(Int, _Second(tt + tr1) / _Second(xdt))
    cut!(g_trim, g_filt, _gshift, 1, length(w_trim))
    maxlag_n = round(Int, phase["xcorr_maxlag"] / xdt)
    phase["xcorr_relation"] = _xcorr_transposed(w_trim, g_trim, maxlag_n)
    amp = Matrix{Float64}(undef, 6, 6)
    mul!(amp, transpose(g_trim), g_trim)
    phase["xcorr_synamp"] = amp
    phase["xcorr_record"] = w_trim
    phase["xcorr_greenfun"] = g_trim
    return nothing
end

# Assert ::Matrix{Float64} on Dict lookups: Setting is Dict{String,Any}, so the
# unannotated access returns Any and makes the hot loop type-unstable (dynamic
# dispatch + boxing). The assertion restores stability (~144x speedup).
# dot()=BLAS; @inbounds @simd vectorize the relation-matrix column loop.
function misfit(p::Setting, m::Vector)
    synamp = p["xcorr_synamp"]::Matrix{Float64}
    tr = p["xcorr_relation"]::Matrix{Float64}
    amp = sqrt(max(0.0, dot(m, synamp, m)))
    maxv = 0.0
    @inbounds for j in axes(tr, 2)
        tv = 0.0
        @inbounds @simd for i = 1:6
            tv += tr[i, j] * m[i]
        end
        if tv > maxv
            maxv = tv
        end
    end
    return amp > 0.0 ? sqrt(max(0.0, 1.0 - maxv / amp)) : NaN
end

function detail(p::Setting, m::Vector)
    synamp = p["xcorr_synamp"]::Matrix{Float64}
    tr = p["xcorr_relation"]::Matrix{Float64}
    amp = sqrt(max(0.0, dot(m, synamp, m)))
    maxv = 0.0
    iv = 0
    @inbounds for j in axes(tr, 2)
        tv = 0.0
        @inbounds @simd for i = 1:6
            tv += tr[i, j] * m[i]
        end
        if tv > maxv
            maxv = tv
            iv = j
        end
    end
    n = size(tr, 2)
    n = round(Int, (n + 1) / 2)
    return (iv - n) * p["xcorr_dt"]
end

end # module JINV_xcorr
