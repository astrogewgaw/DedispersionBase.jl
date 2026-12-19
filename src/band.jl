"""
    KDM

Dispersion constant, `e² / (2π mₑ c)`, in MHz² pc⁻¹ cm³ s.
"""
const KDM = 4.1488064239e3

"""
    chanfreq(fₕ, Δf, nf, c)

Centre frequency of channel `c` (`1 ≤ c ≤ nf`) of a band of `nf` channels with
total bandwidth `Δf`, whose highest channel is centred at `fₕ`, highest first:
`fₕ - (c - 1) * Δf / nf`.
"""
chanfreq(fₕ, Δf, nf, c) = fₕ - (c - 1) * Δf / nf

"""
    delay(f, fᵣ, δt, dm; kdm = KDM)

Dispersion delay of frequency `f` relative to `fᵣ` (both in MHz), at DM `dm`
(pc cm⁻³), in whole samples of `δt` seconds, with the dispersion constant
`kdm`.
"""
delay(f, fᵣ, δt, dm; kdm::Real = KDM) = round(Int, kdm * dm * (inv(f)^2 - inv(fᵣ)^2) / δt)

"""
    checkband(fₕ, Δf, nf, δt; minchans = 1, strict = false) -> fₗ

Checks the band and sampling of a plan: at least `minchans` channels, a
positive sampling time, a non-negative bandwidth (positive with `strict =
true`), and a positive lowest channel frequency, which it returns.
"""
function checkband(fₕ, Δf, nf, δt; minchans::Integer = 1, strict::Bool = false)
    nf ≥ minchans || throw(
        ArgumentError(
            "need at least $minchans channel$(minchans == 1 ? "" : "s"), got nf = $nf"
        ),
    )
    δt > 0 || throw(ArgumentError("sampling time must be positive, got δt = $δt"))
    if strict
        Δf > 0 || throw(ArgumentError("bandwidth must be positive, got Δf = $Δf"))
    else
        Δf ≥ 0 || throw(ArgumentError("bandwidth must be non-negative, got Δf = $Δf"))
    end
    fₗ = chanfreq(fₕ, Δf, nf, nf)
    fₗ > 0 || throw(ArgumentError("lowest channel frequency must be positive, got $fₗ MHz"))
    return fₗ
end

"""
    checkdms(dms)

Checks that there is at least one DM, and that none is negative.
"""
function checkdms(dms)
    isempty(dms) && throw(ArgumentError("need at least one DM"))
    all(≥(0), dms) || throw(ArgumentError("DMs must be non-negative"))
    return nothing
end
