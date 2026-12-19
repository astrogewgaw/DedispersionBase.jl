"""
    AbstractDedisperser

Supertype of streaming dedispersers, which are fed a stream block by block
with [`process!`](@ref) and restarted with [`reset!`](@ref).
"""
abstract type AbstractDedisperser end

"""
    process!(sd, I)

Adds the block `I` to the stream of `sd`, and returns every output that can
now be produced.
"""
function process! end

"""
    reset!(sd)

Drops the state kept between blocks, to start a new stream.
"""
function reset! end

"""
    appendrows(buf, n, X) -> (buf, n)

Appends the rows of `X` to the first `n` rows of `buf`, growing it (at least
twofold) if needed. Returns the buffer, which may be new, and its number of
rows in use.
"""
function appendrows(buf::Matrix, n::Int, X::AbstractMatrix)
    m = n + size(X, 1)
    if m > size(buf, 1)
        new = similar(buf, max(m, 2size(buf, 1)), size(buf, 2))
        copyto!(view(new, 1:n, :), view(buf, 1:n, :))
        buf = new
    end
    copyto!(view(buf, (n + 1):m, :), X)
    return buf, m
end

"""
    droprows!(buf, n, used) -> n - used

Drops the first `used` of the `n` rows in use of `buf`, moving the rest up.
"""
function droprows!(buf::Matrix, n::Int, used::Int)
    @inbounds for c in axes(buf, 2), t in 1:(n - used)
        buf[t, c] = buf[used + t, c]
    end
    return n - used
end

"""
    Dedisperser(plan, T = Float32) -> AbstractDedisperser

A dedisperser for a stream of data, block by block, with `plan`. Feed it
blocks with [`process!`](@ref), each an `nf × nb` matrix (or a lazy transpose
of time-first data) of any length `nb`; it returns every output sample that can
now be produced. Stacked in order, the outputs are those of dedispersing the
whole stream at once. The samples that later outputs still need are kept
between blocks, in a buffer of eltype `T`. [`reset!`](@ref) starts a new
stream.

For most plans, this is a [`StreamDedisperser`](@ref); some packages return a
dedisperser of their own.
"""
function Dedisperser end

function Dedisperser(
        plan::AbstractDedispersionPlan, ::Type{T} = Float32
    ) where {T <: Real}
    return StreamDedisperser(plan, T)
end

"""
    StreamDedisperser(plan, T = Float32)

The [`Dedisperser`](@ref) for any plan whose output sample `t` needs input
samples `t - streamhistory(plan)` to `t + maxdelay` only. Plans adjust it with
the hooks [`streamhistory`](@ref), [`consumed`](@ref), [`streamblock`](@ref),
[`dedisperse_stream!`](@ref), [`checkstream`](@ref) and
[`streamreset!`](@ref).
"""
mutable struct StreamDedisperser{P <: AbstractDedispersionPlan, T <: Real} <:
    AbstractDedisperser
    plan::P
    buf::Matrix{T}  # time-first: rows 1:n hold the pending samples
    n::Int
end

function StreamDedisperser(
        plan::P, ::Type{T} = Float32
    ) where {P <: AbstractDedispersionPlan, T <: Real}
    checkstream(plan)
    return reset!(
        StreamDedisperser{P, T}(plan, Matrix{T}(undef, 0, nchans(plan)), 0)
    )
end

"""
    streamhistory(plan)

Input samples before an output's own that the output needs, taken as zero at
the start of a stream: 0 by default.
"""
streamhistory(::AbstractDedispersionPlan) = 0

"""
    consumed(plan, nout)

Input samples used up by `nout` output samples: `nout` by default.
"""
consumed(::AbstractDedispersionPlan, nout) = nout

"""
    streamblock(plan)

`nothing` by default, for plans that take any number of samples. Plans for
blocks of a fixed length `nt` return `nt`: the stream is then cut into blocks
of `nt` samples, which go through the plan in turn.
"""
streamblock(::AbstractDedispersionPlan) = nothing

"""
    checkstream(plan)

Throws if `plan` cannot dedisperse a stream; by default it can.
"""
checkstream(::AbstractDedispersionPlan) = nothing

"""
    streamreset!(plan)

Resets the state that `plan` itself keeps between blocks, if any.
"""
streamreset!(::AbstractDedispersionPlan) = nothing

"""
    dedisperse_stream!(out, X, plan)

Dedisperses the buffered time-first samples `X`, whose first
`streamhistory(plan)` rows are history, into `out`. By default, with no
history, [`dedisperse_timefirst!`](@ref).
"""
function dedisperse_stream!(out, X, p::AbstractDedispersionPlan)
    return dedisperse_timefirst!(out, X, p)
end

function process!(sd::StreamDedisperser{P, T}, I::AbstractMatrix{<:Real}) where {P, T}
    p = sd.plan
    It = timefirst(I)
    size(It, 2) == nchans(p) || throw(
        DimensionMismatch(
            "input has $(size(It, 2)) channels, plan has $(nchans(p))"
        ),
    )
    sd.buf, sd.n = appendrows(sd.buf, sd.n, It)
    A = outeltype(p, T)
    B = streamblock(p)
    return if B === nothing
        nout = max(0, nsamples(p, sd.n - streamhistory(p)))
        nout == 0 && return Matrix{A}(undef, 0, ndms(p))
        out = Matrix{A}(undef, nout, ndms(p))
        dedisperse_stream!(out, view(sd.buf, 1:sd.n, :), p)
        sd.n = droprows!(sd.buf, sd.n, consumed(p, nout))
        out
    else
        k = sd.n ÷ B
        outs = [
            dedisperse_timefirst!(
                Matrix{A}(undef, nsamples(p, B), ndms(p)),
                view(sd.buf, ((j - 1) * B + 1):(j * B), :),
                p,
            ) for j in 1:k
        ]
        sd.n = droprows!(sd.buf, sd.n, k * B)
        isempty(outs) ? Matrix{A}(undef, 0, ndms(p)) : reduce(vcat, outs)
    end
end

function reset!(sd::StreamDedisperser)
    H = streamhistory(sd.plan)
    size(sd.buf, 1) < H && (sd.buf = similar(sd.buf, H, size(sd.buf, 2)))
    fill!(view(sd.buf, 1:H, :), zero(eltype(sd.buf)))
    sd.n = H
    streamreset!(sd.plan)
    return sd
end
