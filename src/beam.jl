# Beam-shaped spectra: a focused beam (a cone of plane waves) and a Gaussian spread
# of one layer's thickness across the beam spot, averaged by intensity.
#
# A detector measures total power, and the plane-wave components of a beam carry
# power independently, so R and T of a beam are intensity-weighted averages of the
# plane-wave R and T over the rays of the pupil. That holds for a thermal FTIR
# source and for a coherent laser beam alike.

"""
    FocusedBeam(half_angle; profile=:uniform, inner_angle=0.0)

The angular content of a beam focused onto the stack: a cone around the angle of
incidence `θ` passed to [`beam_transfer`](@ref).

- `half_angle`: cone half-angle in radians. For `profile=:uniform` it is the edge of
  the filled pupil (an f/N lens gives `atan(1/(2N))`); for `profile=:gaussian` it is
  the 1/e² intensity half-angle, and the pupil is truncated at twice that value.
- `profile`: `:uniform` (filled pupil) or `:gaussian` (Gaussian beam).
- `inner_angle`: central obscuration in radians, as in a Cassegrain objective
  (default `0.0`).

Rays are distributed in the pupil coordinate `ρ = sin(angle from the beam axis)`,
the in-plane wavevector, with intensity weight uniform in `ρ²` (uniform pupil) or
`∝ exp(−2ρ²/sin²(half_angle))` (Gaussian pupil).
"""
struct FocusedBeam
    half_angle::Float64
    profile::Symbol
    inner_angle::Float64
    function FocusedBeam(half_angle::Real; profile::Symbol=:uniform, inner_angle::Real=0.0)
        0 < half_angle < π / 2 || throw(ArgumentError("half_angle must be in (0, π/2) rad, got $half_angle"))
        profile in (:uniform, :gaussian) ||
            throw(ArgumentError("profile must be :uniform or :gaussian, got :$profile"))
        0 ≤ inner_angle < half_angle ||
            throw(ArgumentError("inner_angle must satisfy 0 ≤ inner_angle < half_angle, got $inner_angle"))
        new(Float64(half_angle), profile, Float64(inner_angle))
    end
end

"""
    GaussianSpread(sigma)

A Gaussian distribution of a layer's thickness across the beam spot, with standard
deviation `sigma` (same length unit as the layer thickness, μm). A Gaussian beam of
1/e² radius `w` on a wedge that changes the thickness by `Δ` over one radius sees
`sigma = Δ/2`.

[`beam_transfer`](@ref) averages over the spread analytically: each round-trip phase
harmonic of the layer is damped by a Gaussian factor (the partial-coherence method of
Katsidis & Siapkas, Appl. Opt. 41, 3978 (2002)). As `sigma` grows the result tends
to the incoherent layer of `transfer(...; incoherent=)`.
"""
struct GaussianSpread
    sigma::Float64
    function GaussianSpread(sigma::Real)
        (isfinite(sigma) && sigma ≥ 0) || throw(ArgumentError("sigma must be finite and ≥ 0, got $sigma"))
        new(Float64(sigma))
    end
end

"""
    BeamResult

Beam-averaged power coefficients returned by [`beam_transfer`](@ref):
`Rp`, `Tp` for a polarizer in the plane of incidence of the beam axis, `Rs`, `Ts`
for a polarizer across it. Each is the total reflected or transmitted power (co- and
cross-polarized) per unit incident power. `evaluations` counts plane-wave
calculations. Unpolarized light is the mean of the p and s values.
"""
struct BeamResult
    Rp::Float64
    Tp::Float64
    Rs::Float64
    Ts::Float64
    evaluations::Int
end

# ---------------------------------------------------------------------------------
# Plane-wave powers with an optional analytic thickness spread
# ---------------------------------------------------------------------------------

# (Rpp, Tpp, Rss, Tss) of one plane wave. `spread` is nothing or (g, σ).
function _plane_powers(λ, layers, θ, sd, inc, spread)
    if spread === nothing || spread[2] == 0
        r = transfer(λ, layers; θ=θ, sheets=sd, incoherent=inc)
        return (r.Rpp, r.Tpp, r.Rss, r.Tss)
    end
    return _spread_powers(ComplexF64, λ, layers, θ, 1.0, sd, inc === nothing ? Int[] : inc, spread...)
end

function _spread_powers(::Type{C}, λ, layers, θ, μ, sd, idx, g, σ) where {C}
    N = length(layers)
    k0 = 2π / λ
    bounds = [1; idx; N]
    ok_a, ε_a = _boundary_epsilon(C, layers[1], λ)
    ok_a || throw(ArgumentError("the ambient index does not fit $C"))
    k_par = √ε_a * sin(θ)
    nb = length(bounds) - 1
    blocks = Vector{Any}(undef, nb)     # per block: (Pp, Ps) or the spread block's parts
    atten = zeros(nb)                   # attenuation of the incoherent layer before block j
    spread_block = 0
    for j in 1:nb
        a, b = bounds[j], bounds[j + 1]
        ok, ε_lo = _boundary_epsilon(C, layers[a], λ)
        ok2, ε_hi = _boundary_epsilon(C, layers[b], λ)
        (ok && ok2) || throw(ArgumentError("a boundary index does not fit $C"))
        if j > 1
            q_m = _forward_branch(sqrt(complex(μ * ε_lo - k_par^2)))
            atten[j] = exp(-2 * k0 * imag(q_m) * layers[a].thickness)
        end
        if a < g < b
            blocks[j] = _spread_block_parts(C, λ, layers, a, b, g, k_par, μ, sd, ε_lo, ε_hi, k0)
            spread_block = j
        else
            blocks[j] = _block_powers_checked(C, λ, layers, a, b, k_par, μ, sd, ε_lo, ε_hi)
        end
    end
    parts = blocks[spread_block]
    κσ = real(parts.κ) * σ
    chain(sb) = begin
        Pp = Ps = nothing
        for j in 1:nb
            Qp, Qs = j == spread_block ? sb : blocks[j]
            if Pp === nothing
                Pp, Ps = Qp, Qs
            else
                Pp = _chain_powers(Pp, atten[j], Qp); Ps = _chain_powers(Ps, atten[j], Qs)
            end
        end
        (Pp[1], Pp[2], Ps[1], Ps[2])
    end
    if nb == 1
        # the spread block is the whole stack: the Gaussian average is analytic
        damp(m) = exp(-2 * m^2 * κσ^2)
        return chain((_spread_side(parts.p1, parts.p2, parts.e2, damp, parts.fp...),
                      _spread_side(parts.s1, parts.s2, parts.e2, damp, parts.fs...)))
    end
    # Incoherent layers around the spread block chain its powers nonlinearly, so the
    # average is taken over the chained result. Only the round-trip phase of the
    # spread layer depends on its thickness, so each node costs a few scalar
    # operations: the midpoint rule over ±6σ, with enough nodes to resolve the
    # narrowest resonance of the block within that phase range.
    ymax = max(abs(parts.p1.rb * parts.p2.rf), abs(parts.s1.rb * parts.s2.rf)) * abs(parts.e2)
    width = max(1 - ymax, 1e-4)
    n = clamp(ceil(Int, 8 * 24 * κσ / width), 64, 40_000)
    acc = (0.0, 0.0, 0.0, 0.0); wsum = 0.0
    for i in 1:n
        x = -6 + 12 * (i - 0.5) / n           # Δd / σ
        w = exp(-x^2 / 2)
        e2x = parts.e2 * cis(2 * κσ * x)
        one_(m) = m == 0 ? 1.0 : 0.0          # no damping: the coherent block at this Δd
        sb = (_spread_side(parts.p1, parts.p2, e2x, one_, parts.fp...),
              _spread_side(parts.s1, parts.s2, e2x, one_, parts.fs...))
        v = chain(sb)
        acc = acc .+ w .* v; wsum += w
    end
    return acc ./ wsum
end

function _block_powers_checked(::Type{C}, λ, layers, a, b, k_par, μ, sd, ε_a, ε_b) where {C}
    res = _block_powers(C, λ, layers, a, b, k_par, μ, sd, ε_a, ε_b)
    res isa _Widen && throw(ArgumentError("beam_transfer supports Float64 inputs only"))
    return res
end

function _block_amplitudes(::Type{C}, λ, layers, a, b, k_par, μ, sd, ε_a, ε_b) where {C}
    res = _block_matrices_2x2(C, λ, layers, a, b, k_par, μ, sd, ε_a, ε_b)
    res isa _Widen && throw(ArgumentError("beam_transfer supports Float64 inputs only"))
    res === nothing && throw(ArgumentError(
        "a thickness spread needs the layers around it to decouple s and p (see `isdecoupled`)"))
    Mp, Ms, med_a, med_b = res
    return _amplitudes(Mp), _amplitudes(Ms), med_a, med_b
end

function _amplitudes(M)
    tf = 1 / M[1, 1]
    return (rf = M[2, 1] * tf, tf = tf, rb = -M[1, 2] * tf, tb = (M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1]) * tf)
end

# Spread-averaged (Rf, Tf, Rb, Tb) of the coherent block layers[a:b] whose interior
# layer g has a Gaussian thickness spread σ. The block splits at g into
# layers[a:g] (amplitudes 1) and layers[g:b] (amplitudes 2); with the round-trip
# factor y = rb1·rf2·e^{2iδ}, δ = k0·q_g·d_g,
#   t  = tf1·e^{iδ}·tf2 / (1 − y),   r = rf1 + tf1·tb1·rf2·e^{2iδ} / (1 − y)
# expand in powers of e^{2iδ}. A thickness change Δd shifts the phase of the m-th
# harmonic by 2m·Re(k0 q_g)·Δd, so the Gaussian average multiplies it by
# D_m = exp(−2 m² (Re(k0 q_g) σ)²). The attenuation exp(−Im(k0 q_g)·Δd) is taken at the
# mean thickness (exact for a transparent layer; accurate when Im(k0 q_g)·σ ≪ 1).
function _spread_block_parts(::Type{C}, λ, layers, a, b, g, k_par, μ, sd, ε_a, ε_b, k0) where {C}
    _isotropic_boundary(layers[g]) ||
        throw(ArgumentError("the spread layer $g must be isotropic and non-magnetic"))
    ok, ε_g = _boundary_epsilon(C, layers[g], λ)
    ok || throw(ArgumentError("the spread layer index does not fit $C"))
    p1, s1, med_a, med_g = _block_amplitudes(C, λ, layers, a, g, k_par, μ, sd, ε_a, ε_g)
    p2, s2, _, med_b = _block_amplitudes(C, λ, layers, g, b, k_par, μ, sd, ε_g, ε_b)
    q_g = _forward_branch(sqrt(complex(μ * ε_g - k_par^2)))
    κ = k0 * q_g
    e2 = exp(2im * κ * layers[g].thickness)                # e^{2iδ} at the mean thickness
    return (p1=p1, p2=p2, s1=s1, s2=s2, e2=e2, κ=κ,
            fp=(med_a.Sp_f[3], med_g.Sp_f[3], med_b.Sp_f[3]),
            fs=(med_a.Ss_f[3], med_g.Ss_f[3], med_b.Ss_f[3]))
end

# Gauss–Legendre nodes and weights on [−1, 1] (Golub–Welsch), cached by n.
const _GL_CACHE = Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}()
const _GL_LOCK = ReentrantLock()
function _gauss_legendre(n)
    lock(_GL_LOCK) do
        get!(_GL_CACHE, n) do
            β = [k / sqrt(4k^2 - 1) for k in 1:n-1]
            E = eigen(SymTridiagonal(zeros(n), β))
            (E.values, 2 .* E.vectors[1, :] .^ 2)
        end
    end
end

# Σ_{m≥1} y^m D_m and Σ_{m≥0} y^m D_{m+1}, truncated once |y|^m D_m < tol
function _damped_sums(y, damp; tol=1e-13, mmax=1_000_000)
    s1 = zero(y); s0 = zero(y)
    term = one(y)                       # y^m
    m = 0
    while m < mmax
        s0 += term * damp(m + 1)
        m += 1
        term *= y
        dm = damp(m)
        t = term * dm
        s1 += t
        (abs(term) * max(dm, damp(m + 1)) < tol) && break
    end
    return s1, s0
end

function _spread_side(c1, c2, e2, damp, fa, fg, fb)
    # forward: incident from the a side
    y = c1.rb * c2.rf * e2
    if damp(1) == 0      # no damping requested (a single thickness): closed form
        S1 = zero(y); S0 = 1 / (1 - y); inv_mod = 1 / abs2(1 - y)
    else
        S1, S0 = _damped_sums(y, damp)
        inv_mod = (1 + 2 * real(S1)) / (1 - abs2(y))   # ⟨1/|1 − y E|²⟩
    end
    A = abs(e2)                                         # |e^{iδ}|²
    Tf = abs2(c1.tf) * abs2(c2.tf) * A * inv_mod * fb / fa
    g0 = c1.tf * c1.tb * c2.rf * e2
    Rf = abs2(c1.rf) + 2 * real(conj(c1.rf) * g0 * S0) + abs2(g0) * inv_mod
    # backward: incident from the b side
    Tb = abs2(c2.tb) * abs2(c1.tb) * A * inv_mod * fa / fb
    h0 = c2.tb * c2.tf * c1.rb * e2
    Rb = abs2(c2.rb) + 2 * real(conj(c2.rb) * h0 * S0) + abs2(h0) * inv_mod
    return (Rf, Tf, Rb, Tb)
end

# ---------------------------------------------------------------------------------
# Pupil sampling
# ---------------------------------------------------------------------------------

# Pupil radius ρ (sine of the angle from the beam axis) at CDF value u ∈ [0, 1].
function _pupil_rho(beam::FocusedBeam, u)
    ρi = sin(beam.inner_angle)
    if beam.profile === :uniform
        ρo = sin(beam.half_angle)
        return sqrt(ρi^2 + u * (ρo^2 - ρi^2))
    end
    ρ0 = sin(beam.half_angle)
    ρm = sin(min(2 * beam.half_angle, deg2rad(89.9)))
    ei, em = exp(-2ρi^2 / ρ0^2), exp(-2ρm^2 / ρ0^2)
    return sqrt(-ρ0^2 / 2 * log(ei - u * (ei - em)))
end

_pupil_max_angle(beam::FocusedBeam) =
    beam.profile === :uniform ? beam.half_angle : min(2 * beam.half_angle, deg2rad(89.9))

# Gauss–Legendre nodes and weights on [0, 1].
function _gauss_legendre01(n)
    x, w = _gauss_legendre(n)
    return (x .+ 1) ./ 2, w ./ 2
end

# Adaptive Simpson of a vector-valued f on [0, 1], starting from `panels` equal
# panels so that a narrow feature cannot hide between the first nodes.
function _adaptive_simpson(f, atol; panels=16, maxdepth=14)
    count = Ref(0)
    F(x) = (count[] += 1; f(x))
    function rec(a, b, fa, fm, fb, whole, tol, depth)
        m = (a + b) / 2
        flm, frm = F((a + m) / 2), F((m + b) / 2)
        left = (m - a) / 6 .* (fa .+ 4 .* flm .+ fm)
        right = (b - m) / 6 .* (fm .+ 4 .* frm .+ fb)
        err = maximum(abs.(left .+ right .- whole))
        (depth ≥ maxdepth || err ≤ 15tol) && return left .+ right .+ (left .+ right .- whole) ./ 15
        return rec(a, m, fa, flm, fm, left, tol / 2, depth + 1) .+ rec(m, b, fm, frm, fb, right, tol / 2, depth + 1)
    end
    xs = range(0.0, 1.0, length=panels + 1)
    fs = [F(x) for x in xs]
    total = zero(fs[1])
    for i in 1:panels
        a, b = xs[i], xs[i+1]
        fm = F((a + b) / 2)
        whole = (b - a) / 6 .* (fs[i] .+ 4 .* fm .+ fs[i+1])
        total = total .+ rec(a, b, fs[i], fm, fs[i+1], whole, atol / panels, 0)
    end
    return total, count[]
end

# Incidence angle and polarizer projections of the ray at pupil (ρ, φ) for a beam
# whose axis makes θc with the stack normal (tilted about y). Returns
# (θ, wp_p, wp_s, ws_p, ws_s): the share of a p- and of an s-polarized input that
# arrives as the ray's local p and s.
function _ray_geometry(θc, ρ, φ)
    bx, by, bz = ρ * cos(φ), ρ * sin(φ), sqrt(max(0.0, 1 - ρ^2))
    c, s = cos(θc), sin(θc)
    d = (bx * c + bz * s, by, -bx * s + bz * c)
    θ = acos(clamp(d[3], -1.0, 1.0))
    h = hypot(d[1], d[2])
    sv = h < 1e-12 ? (0.0, 1.0, 0.0) : (-d[2] / h, d[1] / h, 0.0)       # local s
    pv = (sv[2] * d[3] - sv[3] * d[2], sv[3] * d[1] - sv[1] * d[3], sv[1] * d[2] - sv[2] * d[1])
    function shares(e)
        ed = e[1] * d[1] + e[2] * d[2] + e[3] * d[3]
        er = (e[1] - ed * d[1], e[2] - ed * d[2], e[3] - ed * d[3])
        wp = (er[1] * pv[1] + er[2] * pv[2] + er[3] * pv[3])^2
        ws = (er[1] * sv[1] + er[2] * sv[2] + er[3] * sv[3])^2
        tot = wp + ws
        return tot > 0 ? (wp / tot, ws / tot) : (0.5, 0.5)
    end
    pp, ps = shares((c, 0.0, -s))     # p polarizer: in the plane of incidence of the axis
    sp, ss = shares((0.0, 1.0, 0.0))  # s polarizer
    return θ, pp, ps, sp, ss
end

# ---------------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------------

"""
    beam_transfer(λ, layers; θ=0.0, beam=nothing, spread=nothing, sheets=nothing,
                  incoherent=nothing, quality=:accurate, atol=1e-4, azimuths=12)

Reflectance and transmittance of a beam rather than a single plane wave: the
intensity average of [`transfer`](@ref) over the rays of a [`FocusedBeam`](@ref)
centred on the angle of incidence `θ`, and over a [`GaussianSpread`](@ref) of one
layer's thickness across the beam spot. Returns a [`BeamResult`](@ref) with the
totals for a p and an s polarizer.

- `beam`: a `FocusedBeam`, or `nothing` for a plane wave at `θ`.
- `spread`: `layer_index => GaussianSpread(σ)` (one interior layer), or `nothing`.
  The average over thickness is analytic, so it costs the same as one plane wave.
- `sheets`, `incoherent`: as for `transfer`.
- `quality`: `:accurate` samples the pupil adaptively per wavelength, radially and
  around the axis, to an absolute tolerance `atol` on R and T; `:draft` uses 8 fixed
  rays per azimuth (for slider drags).
- `azimuths`: rays around the axis when `θ > 0` (with `θ = 0` the azimuthal average
  is exact and costs nothing). Used by `:draft`; `:accurate` resolves the azimuth
  itself.

The beam average needs a stack whose response does not depend on the azimuth of the
plane of incidence: isotropic, non-magnetic layers. A thickness spread needs the
coherent block around its layer to decouple s and p (see [`isdecoupled`](@ref)).
At `θ = 0` with a full cone the p and s results are equal for an isotropic stack.

```julia
air  = Layer(λ -> 1.0, 0.0)
au   = Layer(drude(9.03, 0.0267), 0.019)
gap  = Layer(λ -> 1.0, 8.92)
caf2 = Layer(λ -> 1.42, 0.0)
cavity = [air, au, gap, au, caf2]
r = beam_transfer(4.455, cavity; beam=FocusedBeam(deg2rad(12); profile=:gaussian),
                  spread=3 => GaussianSpread(0.044))
(r.Tp + r.Ts) / 2
```
"""
function beam_transfer(λ, layers; θ=0.0, beam::Union{Nothing,FocusedBeam}=nothing,
                       spread=nothing, sheets=nothing, incoherent=nothing,
                       quality::Symbol=:accurate, atol::Real=1e-4, azimuths::Integer=12)
    λ = Float64(_to_wavelength_um(λ))
    θc = Float64(_to_radians(θ))
    quality in (:accurate, :draft) || throw(ArgumentError("quality must be :accurate or :draft, got :$quality"))
    azimuths ≥ 2 || throw(ArgumentError("azimuths must be ≥ 2, got $azimuths"))
    N = length(layers)
    sd = sheets === nothing ? nothing : _sheets_dict(sheets)
    _validate_sheet_indices(sd, N)
    inc = incoherent === nothing || isempty(incoherent) ? nothing : _incoherent_indices(incoherent)
    inc === nothing || _validate_incoherent(inc, layers, :auto, :linear)
    sp = _beam_spread(spread, layers, inc)

    if beam === nothing
        Rpp, Tpp, Rss, Tss = _plane_powers(λ, layers, θc, sd, inc, sp)
        return BeamResult(Rpp, Tpp, Rss, Tss, 1)
    end
    all(_isotropic_boundary, layers) || throw(ArgumentError(
        "beam_transfer averages over the azimuth of each ray, so every layer must be " *
        "isotropic and non-magnetic"))
    θc + _pupil_max_angle(beam) < π / 2 || throw(ArgumentError(
        "θ plus the beam's largest ray angle must stay below π/2"))

    plane(θr) = SVector(_plane_powers(λ, layers, θr, sd, inc, sp)...)
    if θc == 0
        # rays at θ = asin(ρ); the azimuthal average gives p = s = (pp + ss)/2
        f(u) = plane(asin(_pupil_rho(beam, u)))
        v, n = _integrate_u(f, quality, atol)
        R = (v[1] + v[3]) / 2; T = (v[2] + v[4]) / 2
        return BeamResult(R, T, R, T, n)
    end
    quality === :accurate && return _oblique_accurate(plane, beam, θc, Float64(atol))
    # :draft at θ > 0: trapezoid over φ ∈ [0, π] (mirror symmetry) with `azimuths`
    # lines, 8 Gauss–Legendre rays in u per line.
    φs = range(0.0, π, length=azimuths)
    wφ = fill(1.0 / (azimuths - 1), azimuths); wφ[1] /= 2; wφ[end] /= 2
    acc = zero(SVector{4,Float64}); n = 0
    for (k, φ) in enumerate(φs)
        g(u) = begin
            θr, pp, ps, sp_, ss = _ray_geometry(θc, _pupil_rho(beam, u), φ)
            P = plane(θr)        # (Rpp, Tpp, Rss, Tss)
            SVector(pp * P[1] + ps * P[3], pp * P[2] + ps * P[4],
                    sp_ * P[1] + ss * P[3], sp_ * P[2] + ss * P[4])
        end
        v, m = _integrate_u(g, quality, atol)
        acc = acc .+ wφ[k] .* v; n += m
    end
    return BeamResult(acc[1], acc[2], acc[3], acc[4], n)
end

# :accurate at θ > 0. For an isotropic stack a ray's plane-wave response depends
# only on its angle of incidence θr, so the expensive part is one function of one
# variable: tabulate it adaptively over the cone's range of θr (refining where
# linear interpolation is off by more than atol), then integrate the cheap
# interpolated integrand over the pupil (u, φ) on a grid that doubles until R and T
# are within about atol. A narrow mode costs extra table points only where it is,
# whatever the azimuth, so sharp oblique features need no azimuth tuning.
function _oblique_accurate(plane, beam, θc, atol)
    θlo = max(0.0, θc - _pupil_max_angle(beam))
    θhi = θc + _pupil_max_angle(beam)
    xs, fs = _tabulate(plane, θlo, θhi, atol)
    interp(θ) = begin
        i = clamp(searchsortedlast(xs, θ), 1, length(xs) - 1)
        t = clamp((θ - xs[i]) / (xs[i+1] - xs[i]), 0.0, 1.0)
        fs[i] .+ t .* (fs[i+1] .- fs[i])
    end
    function grid(nu, nφ)
        acc = zero(SVector{4,Float64})
        for iφ in 0:nφ
            φ = iφ * π / nφ
            wφ = (iφ == 0 || iφ == nφ) ? 0.5 / nφ : 1.0 / nφ
            for iu in 1:nu
                u = (iu - 0.5) / nu            # midpoint rule: robust for a kinked table
                θr, pp, ps, sp_, ss = _ray_geometry(θc, _pupil_rho(beam, u), φ)
                P = interp(θr)
                acc = acc .+ (wφ / nu) .* SVector(pp * P[1] + ps * P[3], pp * P[2] + ps * P[4],
                                                  sp_ * P[1] + ss * P[3], sp_ * P[2] + ss * P[4])
            end
        end
        return acc
    end
    nu, nφ = 32, 48
    v = grid(nu, nφ)
    while nu < _MAX_PUPIL_GRID
        nu *= 2; nφ *= 2
        w = grid(nu, nφ)
        # midpoint/trapezoid error falls 4× per doubling, so the finer grid is
        # within about a third of the change
        converged = maximum(abs.(w .- v)) ≤ 3atol
        v = w
        converged && break
    end
    return BeamResult(v[1], v[2], v[3], v[4], length(xs))
end

# Largest radial count of the :accurate pupil grid (32 → … → 512, azimuths 1.5×).
const _MAX_PUPIL_GRID = 512

# Adaptive piecewise-linear table of a vector-valued f on [a, b]: `panels` equal
# panels first (so a narrow feature cannot hide between nodes), then each interval
# is halved while its midpoint is off the chord by more than `tol`.
function _tabulate(f, a, b, tol; panels=128, maxdepth=16)
    xs = Float64[]; fs = typeof(f(a))[]
    function rec(x0, f0, x1, f1, depth)
        xm = (x0 + x1) / 2
        fm = f(xm)
        if depth < maxdepth && maximum(abs.(fm .- (f0 .+ f1) ./ 2)) > tol
            rec(x0, f0, xm, fm, depth + 1)
            rec(xm, fm, x1, f1, depth + 1)
        else
            push!(xs, xm); push!(fs, fm)
            push!(xs, x1); push!(fs, f1)
        end
    end
    b > a || (b = a + 1e-12)
    nodes = range(a, b, length=panels + 1)
    prev = f(nodes[1])
    push!(xs, nodes[1]); push!(fs, prev)
    for i in 1:panels
        next = f(nodes[i+1])
        rec(nodes[i], prev, nodes[i+1], next, 0)
        prev = next
    end
    return xs, fs
end

function _integrate_u(f, quality, atol)
    if quality === :draft
        x, w = _gauss_legendre01(8)
        return sum(w[i] .* f(x[i]) for i in eachindex(x)), 8
    end
    return _adaptive_simpson(f, Float64(atol))
end

function _beam_spread(spread, layers, inc)
    spread === nothing && return nothing
    spread isa Pair || throw(ArgumentError("spread must be `layer_index => GaussianSpread(σ)`"))
    g, s = spread
    s isa GaussianSpread || throw(ArgumentError("spread must be `layer_index => GaussianSpread(σ)`"))
    N = length(layers)
    2 ≤ g ≤ N - 1 || throw(ArgumentError("the spread layer index $g must be interior, 2 ≤ i ≤ $(N - 1)"))
    inc !== nothing && g in inc && throw(ArgumentError("the spread layer $g is already incoherent"))
    _decoupled_structure(layers) || throw(ArgumentError(
        "a thickness spread needs an isotropic, non-magnetic ambient and substrate"))
    return (Int(g), s.sigma)
end
