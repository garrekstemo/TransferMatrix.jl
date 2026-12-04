"""
    transfer(λ, layers; θ=0.0, μ=1.0, validate=false, basis=:linear, method=:auto)

Calculate the transmittance and reflectance of a layered structure.

With the default `basis=:linear`, returns a [`TransferResult`](@ref) with fields
`Tpp`, `Tss`, `Rpp`, `Rss` (and cross-polarization terms `Tps`, `Tsp`, `Rps`, `Rsp`).
With `basis=:circular`, returns a [`CircularTransferResult`](@ref).

# Reflectance and transmittance calculation

**Reflectance** uses ``R = |r|^2`` from the transfer matrix coefficients
(Passler & Paarmann 2017, Eq. 17). This is exact for transparent incident
media. For absorbing incident media,
``|r|^2`` is not a true energy ratio — Poynting vectors become non-additive
due to interference cross-terms between incident and reflected waves
(Ortiz & Mochan 2005, JOSA A 22, 2827). Proper treatment of that case
requires the `power_entering` formalism (Byrnes 2016, arXiv:1603.02720),
which is not yet implemented here.

**Transmittance** uses Poynting vectors (energy flux ratio ``S_out / S_in``)
rather than ``|t|^2``, because the transmitted wave propagates in a different
medium than the incident wave. As noted in the 2019 erratum (JOSAB 36, 3246):
``T ≠ |t|^2`` in general; only when the substrate is vacuum does ``T = |t|^2``.

All four linear transmittances are per-output-mode flux ratios: the transmitted
field is decomposed into the two forward substrate eigenmodes (p-like and
s-like), and each channel is that mode's own Poynting z-flux — with its own
wavevector — divided by the incident flux. Distinct eigenmodes of a lossless
substrate carry no cross z-flux, so this decomposition is exact for any
transparent exit medium, isotropic or birefringent, at any incidence angle.
The per-input-polarization energy budgets therefore close exactly for a
lossless stack:

``R_{pp} + R_{ps} + T_{pp} + T_{ps} = 1``, and likewise for s input.

# Arguments
- `λ`: Wavelength in μm (must match units used for layer thicknesses)
- `layers`: Vector of `Layer` objects representing the stack
- `θ`: Angle of incidence in radians (default: 0.0, normal incidence)
- `μ`: Relative magnetic permeability (default: 1.0, non-magnetic)
- `validate`: Check energy conservation R + T ≈ 1 for non-absorbing media (default: false)
- `basis`: Output polarization basis — `:linear` (default) or `:circular`
- `method`: propagation backend — `:auto` (default), `:decoupled` (2×2), `:exp` (matrix exponential, see [`layer_transfer_exp`](@ref)) or `:eig` (eigenmode)
- `incoherent`: index, or collection of indices, of interior layers to treat as
  incoherent (thick) layers; see *Incoherent layers* below (default: `nothing`)

# Incoherent layers

A layer much thicker than the coherence length of the measurement, such as a
millimetre-thick substrate or window in an FTIR spectrometer whose etalon fringes
are finer than the instrument resolution, should be added by intensity rather than
by amplitude. `incoherent=[i, ...]` marks interior layers `i` as incoherent: the
stack is cut at those layers into coherent blocks, each block is solved for its
forward and backward power coefficients, and the blocks are chained through each
incoherent layer's single-pass attenuation `exp(−2k₀ Im(q) d)` with the
intensity-matrix method of Katsidis & Siapkas, Appl. Opt. 41, 3978 (2002),
https://doi.org/10.1364/AO.41.003978. The result is the fringe-averaged spectrum:
for a lossless thick layer it equals the coherent spectrum averaged over one
period of the layer's round-trip phase.

Incoherent layers must be isotropic and non-magnetic, and every coherent block
must decouple s and p (see [`isdecoupled`](@ref)), since the intensity chaining is
done per polarization. Only `basis=:linear` and `method=:auto`/`:decoupled` are
supported, and the cross-polarized terms are zero. Sheets may sit at any interface
of a coherent block. Reflectances are `|r|²` at each interface, so, as for the
ambient, a strongly absorbing incoherent layer only approximates the energy flux.

```julia
air  = Layer(λ -> 1.0, 0.0)
caf2 = Layer(λ -> 1.40, 3000.0)                     # 3 mm window, in μm
film = Layer(λ -> 2.4, 0.5)
transfer(5.0, [air, film, caf2, air]; incoherent=3) # film on a thick CaF₂ window
```

# Automatic differentiation

`transfer` and [`amplitude_coefficients`](@ref) are generic in their number type, so
ForwardDiff dual numbers may enter through layer thicknesses, dispersion functions
(refractive indices), Euler angles, permeabilities, sheet conductivities, `λ`, `θ`
and `μ`, for example to fit a stack to a measured spectrum:

```julia
using ForwardDiff
stack(p) = [Layer(λ -> 1.0, 0.0), Layer(λ -> p[2], p[1]), Layer(λ -> 1.45, 0.0)]
ForwardDiff.gradient(p -> transfer(1.0, stack(p)).Tss, [0.2, 1.8])
```

This holds for `method=:auto`, `:decoupled` and `:exp`, and for incoherent layers.
`:eig` diagonalizes each layer with `eigen`, which has no dual-number method, and
the same applies to an anisotropic or magnetic ambient or substrate whose own
parameters (or `θ`) are differentiated, since its modes are found by
diagonalization on every path. The field and energy functions (`efield`, `hfield`,
`layer_energies`, `mode_amplitudes`) and the sweeps still return `Float64`.

# Numerical backend

`method` selects how the stack is propagated:

- `:auto` (default) uses the 2×2 `:decoupled` path whenever s and p light cannot
  mix at this point, and `:exp` otherwise. The two agree to ~1e-12, and the 2×2
  path is roughly 10× to 100× faster per point.
- `:decoupled` forces the 2×2 path and throws an `ArgumentError` if the stack
  couples s and p. It applies when the ambient and substrate are isotropic and
  non-magnetic, y (normal to the plane of incidence) is a principal axis of every
  interior layer's lab-frame ε and μ, and every sheet has σxy = σyx = 0. That
  includes isotropic layers, unrotated anisotropic layers, optic axes tilted in the
  plane of incidence and μ tensors with gyration axis y. Each polarization then
  propagates through a closed-form 2×2 block of Berreman's Δ and the
  cross-polarized coefficients are exactly zero. See [`isdecoupled`](@ref).
- `:exp` computes each interior layer's transfer matrix as the matrix
  exponential of the Berreman Δ matrix (see [`layer_transfer_exp`](@ref)). It needs
  no eigenmode sorting and is degeneracy-immune, so it handles near-degenerate
  interior layers that `:eig` cannot.
- `:eig` is the eigenmode/dynamical-matrix path, retained as a cross-check.

All agree to ~1e-12 on all supported cases. The 4×4 paths treat the semi-infinite
ambient and substrate by eigenmodes, so the anisotropic-ambient limitation (#71)
is unaffected by `method`; the
2×2 path never takes an anisotropic or magnetic ambient or substrate.

Mackay & Lakhtakia, 2020, https://doi.org/10.1007/978-3-031-02022-3 ;
Higham, 2005, https://doi.org/10.1137/04061101X

# Polarization basis
- `basis=:linear` (default) returns a [`TransferResult`](@ref) in the linear p/s basis.
- `basis=:circular` returns a [`CircularTransferResult`](@ref) in the right/left
  circular basis. R/L are fixed-lab-frame helicities under this package's
  `exp(-iωt)` convention. The Jones matrices transform as `r_circ = C⁻¹ r_lin C`
  with `C = (1/√2)[1 1; i -i]` (columns ordered L, R); the helicity flip on
  reflection is encoded automatically in the opposite signs of `rpp`/`rss`.

  Circular **reflectance** is `|r_circ|²` (a true energy ratio under the same
  condition as linear `R`: transparent incident medium, cf. issue #72). Circular
  **transmittance** maps each circular input through the linear Jones matrix to
  the substrate (p,s) amplitude pair, whose per-eigenmode Poynting flux gives
  the exact total transmitted power for that input; the total is then split
  between the L/R outputs in proportion to `|t_circ|²`. For an **isotropic
  substrate** (degenerate eigenmodes) the split itself is exact, so circular
  `T` is energy-conserving to machine precision (and reduces to `|t_circ|²`
  for a vacuum/index-matched substrate). For an **anisotropic substrate** the
  two transmitted eigenmodes carry different wavevectors and are not circular,
  so the L/R *split* is only the natural `|t_circ|²`-weighted estimate — but
  the per-input total `Trr+Tlr` (resp. `Tll+Trl`) remains exact, so the energy
  budget still closes. (The linear basis is per-mode exact in all channels,
  because the substrate eigenmodes ARE the linear output channels.)
  `validate` applies to the linear basis only.

# Wave Propagation Convention
- Light propagates in the **+z direction** (from first layer toward last layer)
- The first and last layers are treated as semi-infinite media
- θ is measured from the surface normal (z-axis)

# Units
- Wavelength and thicknesses: μm by default. With `using Unitful`, `λ` may carry
  units — a length, or a wavenumber/frequency/photon-energy that maps to
  wavelength (e.g. `1550u"nm"`, `193u"THz"`, `0.8u"eV"`).
- Angle: radians
- Transmittance/Reflectance: dimensionless (0 to 1)

# Physics Validation
When `validate=true`, the function checks:
1. **Bounds**: 0 ≤ R, T ≤ 1 (catches NaN, negative values, numerical instability)
2. **Energy conservation**: R + T ≈ 1 for non-absorbing media (imag(n) < 1e-10)
3. **Absorption bound**: R + T ≤ 1 for absorbing media

Warnings are issued for any violations.
"""
function transfer(λ, layers; θ=0.0, μ=1.0, sheets=nothing, validate::Bool=false, basis::Symbol=:linear, method::Symbol=:auto, incoherent=nothing)
    λ = _to_wavelength_um(λ)
    θ = _to_radians(θ)

    sd = sheets === nothing ? nothing : _sheets_dict(sheets)
    _validate_sheet_indices(sd, length(layers))
    # Element type from everything but the refractive indices; if an index turns out
    # not to fit (a dual-valued dispersion), recompute with the full type. See the
    # note on `_stack_realtype_static`.
    R = _stack_realtype_static(λ, θ, μ, layers, sd)
    if incoherent !== nothing && !isempty(incoherent)
        idx = _incoherent_indices(incoherent)
        _validate_incoherent(idx, layers, method, basis)
        res = _transfer_incoherent(Complex{R}, λ, layers, θ, μ, sd, idx, validate)
        res isa _Widen || return res
        R = _stack_realtype(λ, θ, μ, layers, sd)
        return _transfer_incoherent(Complex{R}, λ, layers, θ, μ, sd, idx, validate)
    end
    res = _transfer_dispatch(R, method, basis, λ, layers, θ, μ, sd, validate)
    res isa _Widen || return res
    R = _stack_realtype(λ, θ, μ, layers, sd)
    return _transfer_dispatch(R, method, basis, λ, layers, θ, μ, sd, validate)
end

# Static dispatch for ordinary Float64 inputs and the common keyword values;
# one dynamic dispatch otherwise.
@inline function _transfer_dispatch(R, method, basis, λ, layers, θ, μ, sd, validate)
    if R === Float64 && basis === :linear
        method === :auto && return _transfer_point(ComplexF64, Val(:auto), Val(:linear), λ, layers, θ, μ, sd, validate)
        method === :exp  && return _transfer_point(ComplexF64, Val(:exp),  Val(:linear), λ, layers, θ, μ, sd, validate)
    end
    return _transfer_point(Complex{R}, Val(method), Val(basis), λ, layers, θ, μ, sd, validate)
end

# Function barrier on the element type `C`: everything below is type-stable.
function _transfer_point(::Type{C}, method::Val, basis::Val, λ, layers, θ, μ, sd, validate) where {C}
    res = _propagate(method, C, λ, layers; θ=θ, μ=μ, sheets=sd)
    res isa _Widen && return res
    M_sys, S = res
    return _assemble(basis, M_sys, S, λ, layers, sd, validate)
end

function _assemble(::Val{:linear}, M_sys, S, λ, layers, sd, validate)
    r, R, t, T = calculate_tr(M_sys)

    # ALL four transmittances are per-output-mode Poynting flux ratios (the
    # |t|² values from calculate_tr(M_sys) are amplitude ratios, not fluxes).
    # Reflectances are |r|² per channel, exact for a transparent isotropic
    # incident medium. R SVector packing: R = (Rpp,Rss,Rsp,Rps).
    Tpp, Tss, _, _, Tps, Tsp = calculate_tr(S)
    Rpp = R[1]
    Rss = R[2]
    Rps = R[4]
    Rsp = R[3]

    if validate
        _validate_physics(λ, layers, Tpp, Tss, Rpp, Rss;
                          sheets=sd, Tps=Tps, Tsp=Tsp, Rps=Rps, Rsp=Rsp)
    end

    return TransferResult(Tpp, Tss, Tps, Tsp, Rpp, Rss, Rps, Rsp)
end

function _assemble(::Val{:circular}, M_sys, S, λ, layers, sd, validate)
    r, _, t, _ = calculate_tr(M_sys)
    return _circular_result(r, t, S.f_out1, S.f_out2, S.in_p[3], S.in_s[3])
end

_assemble(::Val{B}, M_sys, S, λ, layers, sd, validate) where {B} =
    throw(ArgumentError("basis must be :linear or :circular, got :$B"))


"""
    amplitude_coefficients(λ, layers; θ=0.0, μ=1.0, sheets=nothing, method=:auto)

Complex amplitude reflection and transmission coefficients of the stack,
returned as a named tuple `(; rpp, rps, rsp, rss, tpp, tps, tsp, tss)`.
Arguments match [`transfer`](@ref), which reports the corresponding intensities.

Each coefficient is `xᵢₒ` = amplitude of the outgoing mode `o` per unit
amplitude of the incident mode `i`, in the package's polarization basis: the
first index is the **input** polarization and the second the **output**
(`rps` is p in → s out). The amplitudes multiply the unit-norm mode vectors of
[`ModeAmplitudes`](@ref): in the incident medium the amplitude 4-vector at
`z = 0` is `(1, 0, rpp, rps)` for p incidence and `(0, 1, rsp, rss)` for s,
and in the exit medium `(tpp, tps, 0, 0)` / `(tsp, tss, 0, 0)` at the last
interface.

# Sign convention
The backward p mode vector is `−x̂` at normal incidence (`E_modes[3,:] = (−1,0,0)`),
while both s mode vectors are `+ŷ`. At normal incidence on an isotropic stack
the two polarizations are physically identical, so `rpp = −rss` and `tpp = tss`:
`rss` is the reflection coefficient of the tangential electric field itself
(it tends to `−1` for a perfect conductor), and `rpp` carries the extra sign of
the p basis vector.

# Relation to intensities
`Rpp = |rpp|²` etc. (exact for a transparent incident medium). Transmittances
are Poynting-flux ratios, `T = |t|² Re(q_out)/q_in` for isotropic lossless
media (`q = n cos θ`), so `Tss = |tss|²` only when the exit medium equals the
incident medium; see [`transfer`](@ref).
"""
function amplitude_coefficients(λ, layers; θ=0.0, μ=1.0, sheets=nothing, method::Symbol=:auto)
    λ = _to_wavelength_um(λ)
    θ = _to_radians(θ)
    sd = sheets === nothing ? nothing : _sheets_dict(sheets)
    _validate_sheet_indices(sd, length(layers))
    res = _propagate(Val(method), Complex{_stack_realtype_static(λ, θ, μ, layers, sd)}, λ, layers; θ=θ, μ=μ, sheets=sd)
    if res isa _Widen
        res = _propagate(Val(method), _stack_ctype(λ, θ, μ, layers, sd), λ, layers; θ=θ, μ=μ, sheets=sd)
    end
    M_sys, _ = res
    r, _, t, _ = calculate_tr(M_sys)
    # calculate_tr packs r = (rpp, rps, rss, rsp) and t = (tpp, tps, tsp, tss).
    return (; rpp = r[1], rps = r[2], rsp = r[4], rss = r[3],
              tpp = t[1], tps = t[2], tsp = t[3], tss = t[4])
end


"""
    _validate_physics(λ, layers, Tpp, Tss, Rpp, Rss; Tps=0.0, Tsp=0.0, Rps=0.0, Rsp=0.0, atol=1e-6, k_threshold=1e-10)

Validate physical constraints on R and T values:
1. Bounds check: 0 ≤ R, T ≤ 1 (always)
2. Energy conservation: R + T ≈ 1 (for non-absorbing media only)

The energy budget per input polarization includes the cross-polarized channels
(zero unless the caller passes them): `Rpp + Rps + Tpp + Tps ≈ 1` for p input
and `Rss + Rsp + Tss + Tsp ≈ 1` for s input.

Issues warnings if constraints are violated.

Internal function called by `transfer` when `validate=true`.
"""
function _validate_physics(λ, layers, Tpp, Tss, Rpp, Rss;
                           sheets=nothing, Tps=0.0, Tsp=0.0, Rps=0.0, Rsp=0.0,
                           atol=1e-6, k_threshold=1e-10)
    # Check for NaN values (indicates numerical failure)
    if any(isnan, (Tpp, Tss, Rpp, Rss))
        @warn "NaN detected in R/T values" Tpp Tss Rpp Rss
        return nothing
    end

    # Check physical bounds: 0 ≤ R, T ≤ 1
    if Tpp < 0 || Tpp > 1
        @warn "Transmittance Tpp out of bounds [0, 1]" Tpp
    end
    if Tss < 0 || Tss > 1
        @warn "Transmittance Tss out of bounds [0, 1]" Tss
    end
    if Rpp < 0 || Rpp > 1
        @warn "Reflectance Rpp out of bounds [0, 1]" Rpp
    end
    if Rss < 0 || Rss > 1
        @warn "Reflectance Rss out of bounds [0, 1]" Rss
    end

    # Check if all layers are non-absorbing
    layers_lossless = all(layers) do layer
        nx, ny, nz = get_refractive_indices(layer, λ)
        all(n -> abs(imag(n)) < k_threshold, (nx, ny, nz))
    end

    # Sheets are lossless when Re(σ) ≈ 0 (purely reactive). Any in-plane Re(σ) > 0 absorbs.
    sheets_lossless = sheets === nothing || all(values(sheets)) do sheet
        σ = sheet.conductivity(λ)
        all(c -> abs(real(c)) < k_threshold, (σ[1,1], σ[1,2], σ[2,1], σ[2,2]))
    end

    is_lossless = layers_lossless && sheets_lossless

    # Per-input-polarization budgets include the cross-polarized channels
    # (nonzero only for converting anisotropic/gyrotropic stacks).
    sum_p = Tpp + Tps + Rpp + Rps
    sum_s = Tss + Tsp + Rss + Rsp

    if is_lossless
        # Energy conservation: R + T = 1 for lossless media
        if !isapprox(sum_p, 1.0; atol=atol)
            @warn "Energy conservation violated for p-polarization" Tpp Tps Rpp Rps sum=sum_p expected=1.0 deviation=abs(sum_p - 1.0)
        end

        if !isapprox(sum_s, 1.0; atol=atol)
            @warn "Energy conservation violated for s-polarization" Tss Tsp Rss Rsp sum=sum_s expected=1.0 deviation=abs(sum_s - 1.0)
        end
    else
        # For lossy media: R + T ≤ 1
        if sum_p > 1.0 + atol
            @warn "Absorption violation: R + T > 1 for p-polarization" Tpp Tps Rpp Rps sum=sum_p
        end
        if sum_s > 1.0 + atol
            @warn "Absorption violation: R + T > 1 for s-polarization" Tss Tsp Rss Rsp sum=sum_s
        end
    end

    return nothing
end


function _sweep_spectra(outer_vals, inner_vals, ::Val{B}; threads::Bool=true, verbose::Bool=false, make_layers, angle_for, sheets=nothing, method::Symbol=:eig, incoherent=nothing) where {B}
    dims = (length(outer_vals), length(inner_vals))
    M1 = Array{Float64}(undef, dims)
    M2 = Array{Float64}(undef, dims)
    M3 = Array{Float64}(undef, dims)
    M4 = Array{Float64}(undef, dims)
    M5 = Array{Float64}(undef, dims)
    M6 = Array{Float64}(undef, dims)
    M7 = Array{Float64}(undef, dims)
    M8 = Array{Float64}(undef, dims)

    if verbose
        println("Threads: ", Threads.nthreads())
    end

    function compute_row(i)
        layers_i = make_layers(i)
        θ = angle_for(i)
        for j in eachindex(inner_vals)
            result = transfer(inner_vals[j], layers_i; θ=θ, sheets=sheets, basis=B, method=method, incoherent=incoherent)
            if B === :linear
                M1[i, j] = result.Tpp
                M2[i, j] = result.Tss
                M3[i, j] = result.Tps
                M4[i, j] = result.Tsp
                M5[i, j] = result.Rpp
                M6[i, j] = result.Rss
                M7[i, j] = result.Rps
                M8[i, j] = result.Rsp
            else
                M1[i, j] = result.Trr
                M2[i, j] = result.Tll
                M3[i, j] = result.Trl
                M4[i, j] = result.Tlr
                M5[i, j] = result.Rrr
                M6[i, j] = result.Rll
                M7[i, j] = result.Rrl
                M8[i, j] = result.Rlr
            end
        end
    end

    if threads
        Threads.@threads for i in eachindex(outer_vals)
            compute_row(i)
        end
    else
        for i in eachindex(outer_vals)
            compute_row(i)
        end
    end

    return B === :linear ?
        TransferResult(M1, M2, M3, M4, M5, M6, M7, M8) :
        CircularTransferResult(M1, M2, M3, M4, M5, M6, M7, M8)
end

"""
    sweep_wavelength(λs, layers; θ=0.0, threads=true, basis=:linear)

Calculate a transmittance/reflectance spectrum: [`transfer`](@ref) at each wavelength
in `λs`, collected into one result.

Returns a `TransferResult` whose fields (`Tpp`, `Tss`, `Rpp`, …) are vectors of length
`length(λs)` (a `CircularTransferResult` with `basis=:circular`).

# Arguments
- `λs`: wavelengths in μm (or Unitful lengths, wavenumbers, frequencies or energies)
- `layers`: `AbstractVector{<:Layer}` representing the stack
- `θ`: angle of incidence in radians (default: 0.0)
- `sheets`, `method`, `incoherent`: as for [`transfer`](@ref)
- `threads`: compute wavelengths on all threads (default: true)
- `basis`: `:linear` (default) or `:circular`

# Example
```julia
λs = range(0.4, 1.0, length=301)
r = sweep_wavelength(λs, layers; θ=deg2rad(30))
lines(λs, r.Rpp)
```
"""
function sweep_wavelength(λs, layers; θ=0.0, sheets=nothing, threads::Bool=true, basis::Symbol=:linear, method::Symbol=:auto, incoherent=nothing)
    λs = _to_wavelength_um.(λs)
    θ = _to_radians(θ)
    sd = sheets === nothing ? nothing : _sheets_dict(sheets)
    _validate_sheet_indices(sd, length(layers))
    R = basis === :circular ? CircularTransferResult : TransferResult
    isempty(λs) && return R(ntuple(_ -> Float64[], 8)...)
    point(λ) = transfer(λ, layers; θ=θ, sheets=sd, basis=basis, method=method, incoherent=incoherent)
    first_result = point(first(λs))
    results = Vector{typeof(first_result)}(undef, length(λs))
    results[1] = first_result
    if threads
        Threads.@threads for i in 2:length(λs)
            results[i] = point(λs[i])
        end
    else
        for i in 2:length(λs)
            results[i] = point(λs[i])
        end
    end
    return R((getfield.(results, f) for f in fieldnames(typeof(first_result)))...)
end

"""
    sweep_angle(λs, θs, layers; threads=true, verbose=false, basis=:linear)

Calculate transmittance/reflectance spectra over wavelength and angle of incidence.

Returns a `TransferResult` with fields `Tpp`, `Tss`, `Rpp`, `Rss`, each a matrix
of size `(length(θs), length(λs))`.

# Arguments
- `λs`: Vector of wavelengths in μm
- `θs`: Vector of angles of incidence in radians
- `layers`: `AbstractVector{<:Layer}` representing the stack
- `threads`: Enable multithreading (default: true)
- `verbose`: Print thread count info (default: false)
- `basis`: `:linear` (default) → `TransferResult`; `:circular` → `CircularTransferResult` (see [`transfer`](@ref))
- `method`: propagation backend, `:auto` (default), `:decoupled`, `:exp` or `:eig` (see [`transfer`](@ref))
- `incoherent`: indices of thick layers added by intensity (see [`transfer`](@ref))

# Units
- Wavelengths: μm (micrometers) recommended
- Angles: radians
"""
function sweep_angle(λs, θs, layers; sheets=nothing, threads::Bool=true, verbose::Bool=false, basis::Symbol=:linear, method::Symbol=:auto, incoherent=nothing)
    λs = _to_wavelength_um.(λs)
    θs = _to_radians.(θs)
    sd = sheets === nothing ? nothing : _sheets_dict(sheets)
    _validate_sheet_indices(sd, length(layers))
    return _sweep_spectra(θs, λs, Val(basis); threads=threads, verbose=verbose,
        make_layers = _ -> layers,
        angle_for = i -> θs[i],
        sheets = sd, method = method, incoherent = incoherent)
end


"""
    sweep_thickness(λs, ts, layers, t_index; θ=0.0, threads=true, verbose=false, basis=:linear)

Sweep the thickness of a specific layer and calculate transmittance/reflectance spectra.

Returns a `TransferResult` with fields `Tpp`, `Tss`, `Rpp`, `Rss`, each a matrix
of size `(length(ts), length(λs))`.

# Arguments
- `λs`: Vector of wavelengths in μm
- `ts`: Vector of thicknesses in μm to sweep
- `layers`: `AbstractVector{<:Layer}` representing the stack
- `t_index`: Index of the layer (1-based) whose thickness to vary
- `θ`: Angle of incidence in radians (default: 0.0, normal incidence)
- `threads`: Enable multithreading (default: true)
- `verbose`: Print thread count info (default: false)
- `basis`: `:linear` (default) → `TransferResult`; `:circular` → `CircularTransferResult` (see [`transfer`](@ref))
- `method`: propagation backend, `:auto` (default), `:decoupled`, `:exp` or `:eig` (see [`transfer`](@ref))
- `incoherent`: indices of thick layers added by intensity (see [`transfer`](@ref))

# Units
- Wavelengths and thicknesses: μm (micrometers) recommended
- Angle: radians
"""
function sweep_thickness(λs, ts, layers, t_index::Int; θ=0.0, sheets=nothing, threads::Bool=true, verbose::Bool=false, basis::Symbol=:linear, method::Symbol=:auto, incoherent=nothing)
    λs = _to_wavelength_um.(λs)
    ts = _to_um.(ts)
    θ = _to_radians(θ)
    sd = sheets === nothing ? nothing : _sheets_dict(sheets)
    _validate_sheet_indices(sd, length(layers))
    dispersion_func = layers[t_index].dispersion
    layers_base = collect(layers)

    mu_orig = layers[t_index].mu
    return _sweep_spectra(ts, λs, Val(basis); threads=threads, verbose=verbose,
        make_layers = i -> begin
            layers_i = copy(layers_base)
            layers_i[t_index] = Layer(dispersion_func, mu_orig, ts[i])
            layers_i
        end,
        angle_for = _ -> θ,
        sheets = sd, method = method, incoherent = incoherent)
end

@deprecate angle_resolved(λs, θs, layers; kwargs...) sweep_angle(λs, θs, layers; kwargs...)
@deprecate tune_thickness(λs, ts, layers, t_index::Int, θ=0.0; kwargs...) sweep_thickness(λs, ts, layers, t_index; θ=θ, kwargs...)
@deprecate calculate_tr(λ, layers; kwargs...) transfer(λ, layers; kwargs...)
@deprecate electric_field(λ, layers; kwargs...) efield(λ, layers; kwargs...)
