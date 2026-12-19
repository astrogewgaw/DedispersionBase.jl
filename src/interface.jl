"""
    AbstractDedispersionPlan

Supertype of precomputed dedispersion plans (and of stateful engines that act
as plans). A subtype `P` must add methods for

  - `nchans(p::P)`: number of input channels;
  - `ndms(p::P)` and `dms(p::P)`: number of DM trials, and their DMs, one per
    output column;
  - `nsamples(p::P, nt)`: number of output samples from `nt` input samples;
  - [`dedisperse_kernel!(out, It, p::P)`](@ref dedisperse_kernel!).

It may also change the defaults of [`outeltype`](@ref), [`allocout`](@ref),
[`checkinput`](@ref), [`checkio`](@ref), [`maxdelaytext`](@ref), and, for
`DynamicSpectrum` input, [`outsampletime`](@ref), [`outstartoffset`](@ref),
[`outreffreq`](@ref) and [`wrap`](@ref).
"""
abstract type AbstractDedispersionPlan end

"""
    dedisperse_kernel!(out, It, plan)

Dedisperses the time-first `nt × nf` data `It` into `out`, with the input and
output sizes already checked by [`checkio`](@ref). Every plan type adds a
method.
"""
function dedisperse_kernel! end

"""
    outeltype(plan, T)

Eltype of the output of `plan` from input of eltype `T`: by default
[`acctype(T)`](@ref acctype).
"""
outeltype(::AbstractDedispersionPlan, ::Type{T}) where {T} = acctype(T)

"""
    allocout(plan, T, nt)

An uninitialised output for `plan` from `nt` input samples of eltype `T`: by
default an `nsamples(plan, nt) × ndms(plan)` matrix of
[`outeltype(plan, T)`](@ref outeltype), with no rows if there are too few
samples.
"""
function allocout(p::AbstractDedispersionPlan, ::Type{T}, nt) where {T}
    return Matrix{outeltype(p, T)}(undef, max(0, nsamples(p, nt)), ndms(p))
end

"""
    maxdelaytext(plan, nt)

The largest delay of `plan`, in input samples, as text for error messages.
"""
maxdelaytext(p::AbstractDedispersionPlan, nt) = string(nt - nsamples(p, nt))

"""
    checkinput(plan, nt, nf)

Checks that `nt` samples of `nf` channels suit `plan`: by default, that `nf` is
the plan's number of channels and that `nt` is enough for at least one fully
dedispersed sample.
"""
function checkinput(p::AbstractDedispersionPlan, nt, nf)
    nf == nchans(p) ||
        throw(DimensionMismatch("input has $nf channels, plan has $(nchans(p))"))
    nsamples(p, nt) ≥ 1 || throw(
        ArgumentError(
            "$nt samples are too few to dedisperse fully: the largest delay is " *
                "$(maxdelaytext(p, nt)) samples",
        ),
    )
    return nothing
end

"""
    checkio(out, It, plan)

Checks the time-first input `It` with [`checkinput`](@ref), and that `out` is
`nsamples(plan, nt) × ndms(plan)`.
"""
function checkio(out, It, p::AbstractDedispersionPlan)
    nt, nf = size(It)
    checkinput(p, nt, nf)
    sz = (nsamples(p, nt), ndms(p))
    size(out) == sz ||
        throw(DimensionMismatch("output has size $(size(out)), expected $sz"))
    return nothing
end

"""
    dedisperse_timefirst!(out, It, plan)

[`dedisperse!`](@ref) on time-first `nt × nf` data `It`: checks it and `out`
with [`checkio`](@ref), runs [`dedisperse_kernel!`](@ref), and returns `out`.
"""
function dedisperse_timefirst!(out, It, p::AbstractDedispersionPlan)
    checkio(out, It, p)
    dedisperse_kernel!(out, It, p)
    return out
end

"""
    dedisperse!(out, I, plan)

Dedisperses the `nf × nt` dynamic spectrum `I`, highest frequency first, at
every DM in `plan`, into `out`, of size `nsamples(plan, nt) × ndms(plan)` for
most plans, and returns `out`.

The algorithms read each channel's samples contiguously, so `I` is transposed
first, unless it is a lazy transpose (`transpose(It)`, `It'` or
`PermutedDimsArray(It, (2, 1))`) of time-first `nt × nf` data, which is used as
is, without a copy.

    dedisperse!(out, spec::DynamicSpectrum, plan) -> DMTransform

The same on the data of `spec`, put highest frequency first, and returns `out`
wrapped as a `DMTransform` (see [`wrap`](@ref)).
"""
function dedisperse!(out, I::AbstractMatrix{<:Real}, p::AbstractDedispersionPlan)
    return dedisperse_timefirst!(out, timefirst(I), p)
end

"""
    dedisperse(I, plan)
    dedisperse(spec::DynamicSpectrum, plan) -> DMTransform

Allocating version of [`dedisperse!`](@ref), with an output made by
[`allocout`](@ref).
"""
function dedisperse(
        I::AbstractMatrix{T}, p::AbstractDedispersionPlan
    ) where {T <: Real}
    return dedisperse!(allocout(p, T, size(I, 2)), I, p)
end

# Methods on TimeDomainRadioData's `DynamicSpectrum`, which carries its own
# frequencies and sampling time, and is put highest-frequency first with
# `descending`, so none of `fₕ`, `Δf`, `δt` need to be passed.

"""
    nsamples(plan, spec::DynamicSpectrum)

Number of output samples `plan` produces from `spec`.
"""
function nsamples(p::AbstractDedispersionPlan, spec::DynamicSpectrum)
    return nsamples(p, nsamples(spec))
end

"""
    outsampletime(plan, δt)

Sampling time of the output of `plan` from input sampled every `δt`: by
default `δt`.
"""
outsampletime(::AbstractDedispersionPlan, δt) = δt

"""
    outstartoffset(plan)

Input sample, counted from 0, that output sample 1 of `plan` is aligned with:
by default 0, so the output keeps the input's start time.
"""
outstartoffset(::AbstractDedispersionPlan) = 0

"""
    outreffreq(plan, spec::DynamicSpectrum)

Frequency (MHz) that the output times of `plan` refer to: by default the
highest frequency of `spec`.
"""
outreffreq(::AbstractDedispersionPlan, spec) = fhigh(spec)

"""
    wrap(out, spec::DynamicSpectrum, plan)

`out` as a `DMTransform` of `spec`, at the DMs of `plan`, with the sampling
time, start time and reference frequency given by [`outsampletime`](@ref),
[`outstartoffset`](@ref) and [`outreffreq`](@ref).
"""
function wrap(
        out::AbstractMatrix, spec::DynamicSpectrum, p::AbstractDedispersionPlan
    )
    δt = sampletime(spec)
    o = outstartoffset(p)
    t₀ = o == 0 ? starttime(spec) : starttime(spec) + o * δt / 86400
    return DMTransform(
        out, dms(p), outsampletime(p, δt), t₀, info(spec), outreffreq(p, spec)
    )
end

function dedisperse(spec::DynamicSpectrum, p::AbstractDedispersionPlan)
    return wrap(dedisperse(parent(descending(spec)), p), spec, p)
end

function dedisperse!(out, spec::DynamicSpectrum, p::AbstractDedispersionPlan)
    return wrap(dedisperse!(out, parent(descending(spec)), p), spec, p)
end
