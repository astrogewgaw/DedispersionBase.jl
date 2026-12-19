using Aqua
using Test
using Random
using DedispersionBase
using DedispersionBase:
    @dedispersion_api,
    @planforms,
    KDM,
    StreamDedisperser,
    acctype,
    appendrows,
    chanfreq,
    checkband,
    checkdms,
    delay,
    droprows!,
    nchans,
    outeltype,
    outreffreq,
    outsampletime,
    outstartoffset,
    tforeach,
    timefirst,
    transpose_blocked,
    transpose_blocked!
using TimeDomainRadioData

# A toy plan: the sum over channels of the input, each shifted by its delay.
struct ShiftPlan <: AbstractDedispersionPlan
    delays::Vector{Int}
    ds::Int
end
ShiftPlan(delays) = ShiftPlan(delays, 1)

DedispersionBase.nchans(p::ShiftPlan) = length(p.delays)
DedispersionBase.ndms(::ShiftPlan) = 1
DedispersionBase.dms(::ShiftPlan) = [10.0]
DedispersionBase.nsamples(p::ShiftPlan, nt::Integer) = nt - maximum(p.delays)
DedispersionBase.outsampletime(p::ShiftPlan, δt) = p.ds * δt

function DedispersionBase.dedisperse_kernel!(out, It, p::ShiftPlan)
    for t in axes(out, 1)
        out[t, 1] = sum(It[t + p.delays[c], c] for c in axes(It, 2))
    end
    return nothing
end

# The same, with its output shifted in time and referred to another frequency.
struct LatePlan <: AbstractDedispersionPlan end
DedispersionBase.nchans(::LatePlan) = 2
DedispersionBase.ndms(::LatePlan) = 1
DedispersionBase.dms(::LatePlan) = [0.0]
DedispersionBase.nsamples(::LatePlan, nt::Integer) = nt
DedispersionBase.outstartoffset(::LatePlan) = -3
DedispersionBase.outreffreq(::LatePlan, spec) = 100.0
DedispersionBase.outeltype(::LatePlan, ::Type) = Float32
function DedispersionBase.dedisperse_kernel!(out, It, ::LatePlan)
    return (out .= sum(It; dims = 2); out)
end

# A plan built from a band, with the forms of every package's API.
struct BandPlan <: AbstractDedispersionPlan
    delays::Matrix{Int}     # nf × ndm
    dms::Vector{Float64}
    scale::Int
end
function BandPlan(
        fₕ::Real, Δf::Real, nf::Integer, δt::Real, dms::AbstractVector{<:Real}; scale = 1
    )
    checkband(fₕ, Δf, nf, δt)
    checkdms(dms)
    return BandPlan(
        [delay(chanfreq(fₕ, Δf, nf, c), fₕ, δt, dm) for c in 1:nf, dm in dms],
        collect(dms),
        scale,
    )
end
DedispersionBase.nchans(p::BandPlan) = size(p.delays, 1)
DedispersionBase.ndms(p::BandPlan) = length(p.dms)
DedispersionBase.dms(p::BandPlan) = p.dms
DedispersionBase.nsamples(p::BandPlan, nt::Integer) = nt - maximum(p.delays)
function DedispersionBase.dedisperse_kernel!(out, It, p::BandPlan)
    for d in axes(out, 2), t in axes(out, 1)
        out[t, d] = p.scale * sum(It[t + p.delays[c, d], c] for c in axes(It, 2))
    end
    return nothing
end
@planforms BandPlan
@dedispersion_api bdd bdd! BandPlan

# Output `t` needs the sample before it: `x[t - 1] + x[t]`, with a zero before
# the stream.
struct LookbackPlan <: AbstractDedispersionPlan end
DedispersionBase.nchans(::LookbackPlan) = 1
DedispersionBase.ndms(::LookbackPlan) = 1
DedispersionBase.dms(::LookbackPlan) = [0.0]
DedispersionBase.nsamples(::LookbackPlan, nt::Integer) = nt
DedispersionBase.outeltype(::LookbackPlan, ::Type) = Float64
function DedispersionBase.dedisperse_kernel!(out, It, ::LookbackPlan)
    for t in axes(out, 1)
        out[t, 1] = (t > 1 ? It[t - 1, 1] : 0.0) + It[t, 1]
    end
    return nothing
end
DedispersionBase.streamhistory(::LookbackPlan) = 1
function DedispersionBase.dedisperse_stream!(out, X, ::LookbackPlan)
    for t in axes(out, 1)
        out[t, 1] = X[t, 1] + X[t + 1, 1]
    end
    return out
end

# Output `u` sums input samples `2u - 1` and `2u`.
struct PairPlan <: AbstractDedispersionPlan end
DedispersionBase.nchans(::PairPlan) = 1
DedispersionBase.ndms(::PairPlan) = 1
DedispersionBase.dms(::PairPlan) = [0.0]
DedispersionBase.nsamples(::PairPlan, nt::Integer) = nt ÷ 2
DedispersionBase.outeltype(::PairPlan, ::Type) = Float64
function DedispersionBase.dedisperse_kernel!(out, It, ::PairPlan)
    for u in axes(out, 1)
        out[u, 1] = It[2u - 1, 1] + It[2u, 1]
    end
    return nothing
end
DedispersionBase.consumed(::PairPlan, nout) = 2nout

# A stateful plan for blocks of exactly 4 samples: a running sum.
struct RunningPlan <: AbstractDedispersionPlan
    total::Base.RefValue{Float64}
end
DedispersionBase.nchans(::RunningPlan) = 1
DedispersionBase.ndms(::RunningPlan) = 1
DedispersionBase.dms(::RunningPlan) = [0.0]
DedispersionBase.nsamples(::RunningPlan, nt::Integer) = nt
DedispersionBase.outeltype(::RunningPlan, ::Type) = Float64
function DedispersionBase.checkinput(::RunningPlan, nt, nf)
    return nt == 4 || throw(DimensionMismatch("blocks of 4"))
end
DedispersionBase.streamblock(::RunningPlan) = 4
DedispersionBase.streamreset!(p::RunningPlan) = (p.total[] = 0.0)
function DedispersionBase.dedisperse_kernel!(out, It, p::RunningPlan)
    for t in axes(out, 1)
        out[t, 1] = (p.total[] += It[t, 1])
    end
    return nothing
end

function stream(sd, I, sizes)
    outs = Matrix[]
    t = 0
    for nb in sizes
        push!(outs, process!(sd, I[:, (t + 1):(t + nb)]))
        t += nb
    end
    return reduce(vcat, outs)
end

function naive(I, p::ShiftPlan)
    return [
        sum(Int(I[c, t + p.delays[c]]) for c in axes(I, 1)) for
            t in 1:nsamples(p, size(I, 2)), _ in 1:1
    ]
end

@testset "DedispersionBase.jl" begin
    rng = Xoshiro(1)

    @testset "no ambiguities" begin
        @test isempty(Test.detect_ambiguities(DedispersionBase))
    end

    @testset "band" begin
        @test KDM == 4.1488064239e3
        @test chanfreq(500.0, 100.0, 4, 1) == 500.0
        @test chanfreq(500.0, 100.0, 4, 4) == 425.0
        @test delay(400.0, 400.0, 1.0e-3, 100.0) == 0
        @test delay(400.0, 800.0, 1.0e-3, 100.0) ==
            round(Int, KDM * 100 * (1 / 400^2 - 1 / 800^2) / 1.0e-3)
        @test delay(400.0, 800.0, 1.0e-3, 100.0; kdm = 4000.0) ==
            round(Int, 4000 * 100 * (1 / 400^2 - 1 / 800^2) / 1.0e-3)
        @test checkband(500.0, 100.0, 4, 1.0e-3) == 425.0
        @test checkband(500.0, 0.0, 1, 1.0e-3) == 500.0
        @test_throws ArgumentError checkband(500.0, 100.0, 0, 1.0e-3)
        @test_throws ArgumentError checkband(500.0, 100.0, 1, 1.0e-3; minchans = 2)
        @test_throws ArgumentError checkband(500.0, 100.0, 4, 0.0)
        @test_throws ArgumentError checkband(500.0, -1.0, 4, 1.0e-3)
        @test_throws ArgumentError checkband(500.0, 0.0, 4, 1.0e-3; strict = true)
        @test_throws ArgumentError checkband(100.0, 200.0, 4, 1.0e-3)
        @test checkdms([0.0, 1.0]) === nothing
        @test_throws ArgumentError checkdms(Float64[])
        @test_throws ArgumentError checkdms([-1.0])
    end

    @testset "acctype" begin
        @test acctype(UInt8) == acctype(Int8) == acctype(Bool) == Int32
        @test acctype(UInt16) == acctype(Int) == Int64
        @test acctype(Float32) == Float32
        @test acctype(Float64) == Float64
        @test acctype(Rational{Int}) == Float64
    end

    @testset "blocked transpose: $T, $(m) × $(n)" for T in (UInt8, Float64),
            (m, n) in ((1, 1), (3, 1000), (65, 257), (130, 300), (64, 4096))

        A = rand(rng, T, m, n)
        @test transpose_blocked(A) == permutedims(A)
        @test transpose_blocked(view(A, :, 1:(n ÷ 2 + 1))) ==
            permutedims(A[:, 1:(n ÷ 2 + 1)])
        B = zeros(T, n, m)
        @test transpose_blocked!(B, A) === B
        @test B == permutedims(A)
    end

    @testset "empty transpose" begin
        @test size(transpose_blocked(zeros(UInt8, 5, 0))) == (0, 5)
        @test size(transpose_blocked(zeros(UInt8, 0, 5))) == (5, 0)
    end

    @testset "transpose errors" begin
        @test_throws DimensionMismatch transpose_blocked!(zeros(3, 3), zeros(3, 4))
    end

    @testset "timefirst" begin
        It = rand(rng, UInt8, 300, 7)
        @test timefirst(transpose(It)) === It
        @test timefirst(It') === It
        @test timefirst(PermutedDimsArray(It, (2, 1))) === It
        @test timefirst(permutedims(It)) == It
    end

    @testset "tforeach: n = $n, ntasks = $k" for n in (0, 1, 7, 1000),
            k in (1, 3, 64)

        hits = zeros(Int, n)
        owner = zeros(Int, n)
        tforeach(n; ntasks = k) do i, tid
            hits[i] += 1
            owner[i] = tid
        end
        @test all(==(1), hits)
        @test all(t -> 1 ≤ t ≤ min(k, max(n, 1)), owner)

        # Per-task scratch, made once per task.
        made = Threads.Atomic{Int}(0)
        sums = zeros(Int, n)
        tforeach(
            n; ntasks = k, scratch = _ -> (Threads.atomic_add!(made, 1); zeros(Int, 1))
        ) do i, s
            s[1] += i
            sums[i] = i
        end
        @test sums == 1:n
        @test made[] == (n == 0 ? 0 : min(k, n))
    end

    @testset "plan interface" begin
        p = ShiftPlan([0, 2, 5])
        I = rand(rng, UInt8, 3, 50)
        ref = naive(I, p)
        out = dedisperse(I, p)
        @test eltype(out) == Int32
        @test out == ref
        @test dedisperse(transpose(permutedims(I)), p) == ref
        @test dedisperse(view(I, :, :), p) == ref
        o = zeros(Int32, 45, 1)
        @test dedisperse!(o, I, p) === o
        @test o == ref
        @test dedisperse(Float32.(I), p) isa Matrix{Float32}

        @test_throws DimensionMismatch dedisperse(rand(rng, UInt8, 4, 50), p)
        @test_throws ArgumentError dedisperse(rand(rng, UInt8, 3, 5), p)
        @test_throws DimensionMismatch dedisperse!(zeros(Int32, 44, 1), I, p)
    end

    @testset "DynamicSpectrum" begin
        I = rand(rng, UInt8, 3, 50)
        p = ShiftPlan([0, 2, 5], 2)
        spec = DynamicSpectrum(
            I;
            fch1 = 1500.0,
            foff = -1.0,
            tsamp = 1.0e-3,
            tstart = 60000.0,
            info = ObservationInfo(source = "toy"),
        )
        @test nsamples(p, spec) == 45
        dmt = dedisperse(spec, p)
        @test dmt isa DMTransform
        @test parent(dmt) == naive(I, p)
        @test dms(dmt) == [10.0]
        @test (sampletime(dmt), starttime(dmt), reffreq(dmt), source(dmt)) ==
            (2.0e-3, 60000.0, 1500.0, "toy")

        up = DynamicSpectrum(
            reverse(I; dims = 1); fch1 = 1498.0, foff = 1.0, tsamp = 1.0e-3
        )
        @test parent(dedisperse(up, p)) == parent(dmt)

        out = zeros(Int32, 45, 1)
        r = dedisperse!(out, spec, p)
        @test r isa DMTransform && parent(r) === out && r == dmt

        q = LatePlan()
        s2 = DynamicSpectrum(
            rand(rng, 2, 10); fch1 = 1500.0, foff = -1.0, tsamp = 1.0e-3, tstart = 60000.0
        )
        d2 = dedisperse(s2, q)
        @test eltype(d2) == Float32
        @test starttime(d2) == 60000.0 - 3 * 1.0e-3 / 86400
        @test reffreq(d2) == 100.0
    end

    @testset "@planforms and @dedispersion_api" begin
        I = rand(rng, UInt8, 8, 3000)
        fₕ, Δf, δt = 1500.0, 200.0, 1.0e-3
        p = BandPlan(fₕ, Δf, 8, δt, range(0, 50, 6))
        ref = bdd(I, p)
        @test ref == dedisperse(I, p)
        @test BandPlan(fₕ, Δf, 8, δt, 0.0, 50.0, 6).delays == p.delays
        @test bdd(I, fₕ, Δf, δt, range(0, 50, 6)) == ref
        @test bdd(I, fₕ, Δf, δt, 0.0, 50.0, 6) == ref
        @test bdd(I, fₕ, Δf, δt, 0, 50, 6) == ref
        @test bdd(I, fₕ, Δf, δt, 0.0, 50.0, 6; scale = 2) == 2ref
        out = similar(ref)
        @test bdd!(out, I, p) === out && out == ref
        fill!(out, 0)
        @test bdd!(out, I, fₕ, Δf, δt, 0.0, 50.0, 6) === out && out == ref
        fill!(out, 0)
        @test bdd!(out, I, fₕ, Δf, δt, range(0, 50, 6)) == ref

        spec = DynamicSpectrum(I; fch1 = fₕ, foff = -Δf / 8, tsamp = δt, tstart = 60000.0)
        @test BandPlan(spec, range(0, 50, 6)).delays == p.delays
        @test BandPlan(spec, 0.0, 50.0, 6).delays == p.delays
        for d in (
                bdd(spec, p),
                bdd(spec, range(0, 50, 6)),
                bdd(spec, 0.0, 50.0, 6),
                bdd(spec, 0, 50, 6),
            )
            @test d isa DMTransform && parent(d) == ref && starttime(d) == 60000.0
        end
        @test parent(bdd(spec, 0.0, 50.0, 6; scale = 2)) == 2ref
        for r in (
                bdd!(similar(ref), spec, p),
                bdd!(similar(ref), spec, range(0, 50, 6)),
                bdd!(similar(ref), spec, 0.0, 50.0, 6),
            )
            @test r isa DMTransform && parent(r) == ref
        end
        @test occursin(
            "bdd(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms; kw...)", string(@doc bdd)
        )
        @test occursin("bdd!(out, I, plan::BandPlan)", string(@doc bdd!))
    end

    @testset "Dedisperser: $name" for (name, p, ref, sizes) in (
            (
                "delays",
                BandPlan(1500.0, 200.0, 8, 1.0e-3, range(0, 50, 6)),
                nothing,
                (1, 37, 500, 0, 2462),
            ),
            ("history", LookbackPlan(), nothing, (1, 1, 7, 991, 1000)),
            ("consumed", PairPlan(), nothing, (1, 2, 3, 995, 999)),
        )
        nf = nchans(p)
        I = rand(rng, UInt8, nf, sum(sizes))
        whole = dedisperse(Float32.(I), p)
        sd = Dedisperser(p)
        @test sd isa StreamDedisperser
        out = stream(sd, I, sizes)
        @test size(out, 2) == ndms(p)
        @test out == whole[1:size(out, 1), :]
        @test size(whole, 1) - size(out, 1) ≤ 1
        reset!(sd)
        @test stream(sd, I, reverse(sizes)) == out
        @test_throws DimensionMismatch process!(sd, rand(UInt8, nf + 1, 10))
    end

    @testset "Dedisperser: blocks" begin
        p = RunningPlan(Ref(0.0))
        I = rand(rng, 1, 22)
        sd = Dedisperser(p, Float64)
        out = stream(sd, I, (3, 2, 9, 8))
        @test vec(out) ≈ cumsum(vec(I))[1:20]
        @test sd.n == 2
        reset!(sd)
        @test p.total[] == 0 && sd.n == 0
        @test vec(process!(sd, I[:, 1:4])) ≈ cumsum(vec(I[:, 1:4]))
        @test size(process!(sd, I[:, 1:3])) == (0, 1)
    end

    @testset "stream buffers" begin
        buf = zeros(Int, 0, 2)
        buf, n = appendrows(buf, 0, [1 10; 2 20])
        @test n == 2 && buf[1:n, :] == [1 10; 2 20]
        buf, n = appendrows(buf, n, [3 30; 4 40; 5 50])
        @test n == 5 && buf[1:n, :] == [1:5 10:10:50]
        @test size(buf, 1) ≥ 5
        n = droprows!(buf, n, 3)
        @test n == 2 && buf[1:n, :] == [4 40; 5 50]
    end

    @testset "Aqua" begin
        Aqua.test_all(DedispersionBase)
    end
end
