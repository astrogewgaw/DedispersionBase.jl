<div align="center">
<h1><code>DedispersionBase.jl</code></h1>
<h4><i>The shared core of the dedispersion packages, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]
[![CI][ci_badge]][ci]
[![Coverage][coverage_badge]][coverage]
[![Code Style: Blue][blue_badge]][blue]
[![Code Style: Runic][runic_badge]][runic]

<br/>
</div>

<div align="justify">

This package is the shared core of the `*Dedispersion.jl` packages: [**`DirectDedispersion.jl`**][direct], [**`SubbandDedispersion.jl`**][subband], [**`TreeDedispersion.jl`**][tree], [**`FourierDedispersion.jl`**][fourier] and [**`FastDedispersion.jl`**][fast], and, for its constant and band helpers, [**`RollingDedispersion.jl`**][rolling]. It holds the API they all share, so each package keeps only its algorithm, and every package has the same API. Users need not load it themselves: each package reexports what they need, and [**`Dedispersion.jl`**][dedispersion] loads them all.

Install it by typing and running:

```bash
] add DedispersionBase
```

in the Julia REPL.

## Usage

The API every package has is shown here for DirectDedispersion's `dd` and `DDPlan`. The other packages differ only in these names and in their plans' keywords:

```julia
plan = DDPlan(fₕ, Δf, nf, δt, dms; kw...)             # any vector of DMs
plan = DDPlan(fₕ, Δf, nf, δt, dmₗ, dmₕ, ndms; kw...)   # ndms DMs, evenly spaced
plan = DDPlan(spec, dms; kw...)                       # from a DynamicSpectrum
plan = DDPlan(spec, dmₗ, dmₕ, ndms; kw...)

out = dd(I, plan)                                     # I: nf × nt, highest frequency first
out = dd(I, fₕ, Δf, δt, dms; kw...)
out = dd(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms; kw...)
dmt = dd(spec, plan)                                  # -> DMTransform
dmt = dd(spec, dms; kw...)
dmt = dd(spec, dmₗ, dmₕ, ndms; kw...)
dd!(out, …)                                           # in place, for each form

sd = Dedisperser(plan)                                # a stream, in blocks of any length
out = process!(sd, block)
reset!(sd)
```

`TreePlan` sets its own DMs, so it takes no DM arguments. Algorithm-specific
parameters are always keywords, e.g. `SubbandPlan(…, dms; nsub, ds, dmₛ)`.
The generic `dedisperse` and `dedisperse!` work with every plan. All delays use
`KDM = 4.1488064239 × 10³` MHz² pc⁻¹ cm³ s.

A package gets all of this from two macros:

```julia
@planforms DDPlan                      # DDPlan(spec, …) and DDPlan(…, dmₗ, dmₕ, ndms)
@dedispersion_api dd dd! DDPlan        # every form of dd and dd!, with their docstrings
```

`dmgrid = false` (for `TreePlan`) leaves out the DM forms.
`@dedispersion_api fastdd fastdd! Union{FDMT,FDMTFFT} FDMT` dispatches on a
union of types and builds plans with `FDMT`.

## The plan interface

A plan type subtypes `AbstractDedispersionPlan` and adds methods for

| Function                        | Returns                                                 |
|:------------------------------- |:------------------------------------------------------- |
| `nchans(plan)`                  | number of input channels                                |
| `ndms(plan)`, `dms(plan)`       | number of DM trials, and their DMs (one per output column) |
| `nsamples(plan, nt)`            | output samples from `nt` input samples                  |
| `dedisperse_kernel!(out, It, plan)` | the algorithm, on time-first `nt × nf` data         |

It then gets `dedisperse`, `dedisperse!`, `nsamples(plan, spec)` and
`Dedisperser(plan)`, with the input and output checked. Lazy transposes of
time-first data (`transpose(It)`, `It'`, `PermutedDimsArray(It, (2, 1))`) are
used without a copy. Anything else is transposed first with `transpose_blocked`.

These optional hooks change the defaults:

| Hook                         | Default                                        |
|:---------------------------- |:---------------------------------------------- |
| `outeltype(plan, T)`         | `acctype(T)`: `Int32` for 8-bit input, `Int64` for other integers, `T` for floats |
| `allocout(plan, T, nt)`      | an `nsamples × ndms` matrix of `outeltype`      |
| `checkinput(plan, nt, nf)`   | the channel count matches, and there is at least one output sample |
| `checkio(out, It, plan)`     | `checkinput`, and `out` is `nsamples × ndms`    |
| `maxdelaytext(plan, nt)`     | the largest delay, for the error message about too few samples |
| `outsampletime(plan, δt)`    | `δt`                                           |
| `outstartoffset(plan)`       | `0` input samples                              |
| `outreffreq(plan, spec)`     | `fhigh(spec)`                                  |
| `wrap(out, spec, plan)`      | a `DMTransform` built from the three hooks above |
| `blockkw(P, nt)`             | no keywords; plans for blocks of a fixed length need `(; nt)` |

### Streaming

`Dedisperser(plan)` is a `StreamDedisperser`, which buffers the input. Each
`process!` produces every output sample the buffered input allows, then drops
the input samples it no longer needs. These hooks adapt it:

| Hook                           | Default | Used by |
|:------------------------------ |:------- |:------- |
| `consumed(plan, nout)`         | `nout` input samples per `nout` outputs | Subband: `nout * ds` |
| `streamhistory(plan)`          | `0` samples of look-behind, zero at the start | Fourier: `guard` |
| `dedisperse_stream!(out, X, plan)` | `dedisperse_timefirst!` | Fourier |
| `streamblock(plan)`            | `nothing` (any length) | Fast: the engine's `nt` |
| `checkstream(plan)`, `streamreset!(plan)` | nothing | Fast: `:valid` mode only, `reset!` the engine |

A package can also add its own `Dedisperser` method. Tree does, because each of
its levels needs a buffer of its own.

## Helpers

- `timefirst`, `transpose_blocked`, `transpose_blocked!`: a tiled, multithreaded
  transpose for any eltype, shape and `AbstractMatrix`.
- `tforeach(f, n; ntasks, scratch)`: runs `f(i, s)` for `i ∈ 1:n`. Work is
  claimed dynamically, and each task has its own scratch `s`.
- `KDM`, `delay(f, fᵣ, δt, dm; kdm)`, `chanfreq`, `checkband`, `checkdms`.
- `appendrows`, `droprows!`: growable time-first buffers for streams.

</div>

[gitmoji]: https://gitmoji.dev
[direct]: https://github.com/astrogewgaw/DirectDedispersion.jl
[subband]: https://github.com/astrogewgaw/SubbandDedispersion.jl
[tree]: https://github.com/astrogewgaw/TreeDedispersion.jl
[fourier]: https://github.com/astrogewgaw/FourierDedispersion.jl
[fast]: https://github.com/astrogewgaw/FastDedispersion.jl
[rolling]: https://github.com/astrogewgaw/RollingDedispersion.jl
[dedispersion]: https://github.com/astrogewgaw/Dedispersion.jl
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/DedispersionBase.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/DedispersionBase.jl?style=for-the-badge
[ci]: https://github.com/astrogewgaw/DedispersionBase.jl/actions/workflows/CI.yml
[ci_badge]: https://img.shields.io/github/actions/workflow/status/astrogewgaw/DedispersionBase.jl/CI.yml?branch=main&label=CI&style=for-the-badge
[coverage]: https://codecov.io/gh/astrogewgaw/DedispersionBase.jl
[coverage_badge]: https://img.shields.io/codecov/c/github/astrogewgaw/DedispersionBase.jl?style=for-the-badge
[blue]: https://github.com/JuliaDiff/BlueStyle
[blue_badge]: https://img.shields.io/badge/code%20style-blue-4495d1.svg?style=for-the-badge
[runic]: https://github.com/fredrikekre/Runic.jl
[runic_badge]: https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black?style=for-the-badge
