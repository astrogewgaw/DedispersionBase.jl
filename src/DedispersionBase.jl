"""
The shared core of the *Dedispersion.jl packages: the plan interface behind
their common, dmt-like API, and the helpers they all need.

A plan type subtypes [`AbstractDedispersionPlan`](@ref) and adds methods for
`nchans`, `ndms`, `dms`, `nsamples(plan, nt)` and
[`dedisperse_kernel!`](@ref). It then gets, for free:

  - [`dedisperse`](@ref) and [`dedisperse!`](@ref) on `nf × nt` matrices and on
    lazy transposes of time-first data, with the input and output checked;
  - the same on TimeDomainRadioData `DynamicSpectrum`s, returning `DMTransform`s;
  - `nsamples(plan, spec)`.

Every plan also streams: [`Dedisperser(plan)`](@ref Dedisperser) takes blocks
of any length with [`process!`](@ref), and [`reset!`](@ref) starts a new
stream.

Each package then defines the same set of functions and constructors with two
macros: [`@dedispersion_api`](@ref) (`xdd(I, plan)`, `xdd(I, fₕ, Δf, δt, dms;
kw...)`, `xdd(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms; kw...)`, the same on a
`DynamicSpectrum`, and `xdd!` for each) and [`@planforms`](@ref) (a plan from a
`DynamicSpectrum`, and from `dmₗ, dmₕ, ndms`).

Helpers: [`timefirst`](@ref) and [`transpose_blocked`](@ref) (a multithreaded
tiled transpose), [`tforeach`](@ref) (dynamic work sharing with per-task
scratch), [`acctype`](@ref), the dispersion constant [`KDM`](@ref),
[`delay`](@ref), [`chanfreq`](@ref), [`checkband`](@ref), [`checkdms`](@ref),
[`appendrows`](@ref) and [`droprows!`](@ref).
"""
module DedispersionBase

using LinearAlgebra: Adjoint, Transpose
using TimeDomainRadioData:
    DMTransform, DynamicSpectrum, bandwidth, descending, fhigh, info, sampletime, starttime

import TimeDomainRadioData: dms, nchans, ndms, nsamples

export AbstractDedispersionPlan, AbstractDedisperser, Dedisperser, dedisperse, dedisperse!
export process!, reset!

include("band.jl")
include("types.jl")
include("transpose.jl")
include("threads.jl")
include("interface.jl")
include("stream.jl")
include("api.jl")

end
