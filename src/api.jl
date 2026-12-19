"""
    blockkw(P, nt)

Keywords that a plan of type `P` needs from the length `nt` of the input it is
built for: none by default. Plans for blocks of a fixed length return `(; nt)`.
"""
blockkw(::Type, nt) = (;)

_mergekw(P, nt, kw) = merge(blockkw(P, nt), kw)

function _option(opts, name, default)
    for o in opts
        Meta.isexpr(o, :(=)) && o.args[1] === name && return o.args[2]
    end
    return default
end

"""
    @planforms P [dmgrid = true]

Defines the constructors that every plan type shares, from its main
constructor `P(fₕ, Δf, nf, δt, args...; kw...)`:

  - `P(spec::DynamicSpectrum, args...; kw...)`: a plan for the band and sampling
    time of `spec` (and its length, through [`blockkw`](@ref));

and with `dmgrid = true`, for plans of arbitrary DM trials,

  - `P(fₕ, Δf, nf, δt, dmₗ, dmₕ, ndms; kw...)` and
    `P(spec::DynamicSpectrum, dmₗ, dmₕ, ndms; kw...)`: `ndms` DMs evenly spaced
    from `dmₗ` to `dmₕ`.
"""
macro planforms(P, opts...)
    dmgrid = _option(opts, :dmgrid, true)
    ex = quote
        $P(spec::$DynamicSpectrum, args...; kw...) = $P(
            $fhigh(spec),
            $bandwidth(spec),
            $nchans(spec),
            $sampletime(spec),
            args...;
            $_mergekw($P, $nsamples(spec), kw)...,
        )
    end
    if dmgrid
        push!(
            ex.args,
            quote
                $P(
                    fₕ::Real,
                    Δf::Real,
                    nf::Integer,
                    δt::Real,
                    dmₗ::Real,
                    dmₕ::Real,
                    ndms::Integer;
                    kw...,
                ) = $P(fₕ, Δf, nf, δt, $range(dmₗ, dmₕ, ndms); kw...)
                $P(spec::$DynamicSpectrum, dmₗ::Real, dmₕ::Real, ndms::Integer; kw...) =
                    $P(spec, $range(dmₗ, dmₕ, ndms); kw...)
            end,
        )
    end
    return esc(ex)
end

"""
    @dedispersion_api name name! P [C = P] [dmgrid = true]

Defines a package's dedispersion functions `name` and `name!`, the same in
every package, on [`dedisperse`](@ref) and [`dedisperse!`](@ref), for plans of
type `P`, built with the constructor `C`:

    name(I, plan)                        name!(out, I, plan)
    name(I, fₕ, Δf, δt, args...; kw...)  name!(out, I, fₕ, Δf, δt, args...; kw...)
    name(spec, plan)                     name!(out, spec, plan)
    name(spec, args...; kw...)           name!(out, spec, args...; kw...)

where `args` are the DM trials (`dms`, or `dmₗ, dmₕ, ndms` with
`dmgrid = true`), and `kw` the keywords of `C`.
"""
macro dedispersion_api(name, name!, P, rest...)
    C = isempty(rest) || Meta.isexpr(first(rest), :(=)) ? P : first(rest)
    dmgrid = _option(rest, :dmgrid, true)
    doc = _apidoc(name, P, dmgrid)
    doc! = _apidoc!(name, name!, P, dmgrid)
    D = DynamicSpectrum
    ex = quote
        $name(I::AbstractMatrix, plan::$P) = $dedisperse(I, plan)
        $name!(out, I::AbstractMatrix, plan::$P) = $dedisperse!(out, I, plan)
        $name(spec::$D, plan::$P) = $dedisperse(spec, plan)
        $name!(out, spec::$D, plan::$P) = $dedisperse!(out, spec, plan)

        $name(I::AbstractMatrix, fₕ::Real, Δf::Real, δt::Real, args...; kw...) =
            $dedisperse(
            I, $C(fₕ, Δf, size(I, 1), δt, args...; $_mergekw($C, size(I, 2), kw)...)
        )
        $name!(out, I::AbstractMatrix, fₕ::Real, Δf::Real, δt::Real, args...; kw...) =
            $dedisperse!(
            out,
            I,
            $C(fₕ, Δf, size(I, 1), δt, args...; $_mergekw($C, size(I, 2), kw)...),
        )

        $name(spec::$D, args...; kw...) = $dedisperse(spec, $C(spec, args...; kw...))
        $name!(out, spec::$D, args...; kw...) =
            $dedisperse!(out, spec, $C(spec, args...; kw...))
        # More specific than the plan-free methods on matrices, of which a
        # `DynamicSpectrum` is one.
        $name(spec::$D, a::Real, b::Real, c::Real, args...; kw...) =
            $dedisperse(spec, $C(spec, a, b, c, args...; kw...))
        $name!(out, spec::$D, a::Real, b::Real, c::Real, args...; kw...) =
            $dedisperse!(out, spec, $C(spec, a, b, c, args...; kw...))

        Base.@doc $doc $name
        Base.@doc $doc! $name!
    end
    return esc(ex)
end

function _apidoc(name, P, dmgrid)
    dmforms = if dmgrid
        """
            $name(I, fₕ, Δf, δt, dms; kw...)
            $name(I, fₕ, Δf, δt, dmₗ, dmₕ, ndms; kw...)
            $name(spec::DynamicSpectrum, dms; kw...)
            $name(spec::DynamicSpectrum, dmₗ, dmₕ, ndms; kw...)
        """
    else
        """
            $name(I, fₕ, Δf, δt; kw...)
            $name(spec::DynamicSpectrum; kw...)
        """
    end
    dmtext = if dmgrid
        " and DM trials: `dms`, or `ndms` DMs evenly spaced from `dmₗ` to `dmₕ`"
    else
        ""
    end
    return """
        $name(I, plan::$P)
        $name(spec::DynamicSpectrum, plan::$P)
    $dmforms
    Dedisperses the `nf × nt` dynamic spectrum `I`, highest frequency first, or the
    TimeDomainRadioData `DynamicSpectrum` `spec`, with a [`$P`](@ref) plan: given, or
    built from the band (`fₕ`, the centre of the highest channel, and `Δf`, the
    total bandwidth, both in MHz), the sampling time `δt` (in seconds)$dmtext, and
    the plan's keywords `kw`. A `spec` carries its own band and sampling time.

    Returns the DM transform, one column per DM, or with `spec`, the same as a
    `DMTransform`. `I` may be a lazy transpose of time-first `nt × nf` data, which
    is used without a copy. This is `DedispersionBase.dedisperse`; see
    [`$(name)!`](@ref) for the in-place version.
    """
end

function _apidoc!(name, name!, P, dmgrid)
    dmforms = if dmgrid
        """
            $name!(out, I, fₕ, Δf, δt, dms; kw...)
            $name!(out, I, fₕ, Δf, δt, dmₗ, dmₕ, ndms; kw...)
            $name!(out, spec::DynamicSpectrum, dms; kw...)
            $name!(out, spec::DynamicSpectrum, dmₗ, dmₕ, ndms; kw...)
        """
    else
        """
            $name!(out, I, fₕ, Δf, δt; kw...)
            $name!(out, spec::DynamicSpectrum; kw...)
        """
    end
    return """
        $name!(out, I, plan::$P)
        $name!(out, spec::DynamicSpectrum, plan::$P)
    $dmforms
    In-place version of [`$name`](@ref): writes the DM transform into `out`, of
    the size `$name` would allocate, and returns it, or with `spec`, returns it
    wrapped as a `DMTransform`. This is `DedispersionBase.dedisperse!`.
    """
end
