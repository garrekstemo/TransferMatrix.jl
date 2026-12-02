# Quick Start

If you just want to get started with a transfer matrix
calculation and plot the transmittance or reflectance 
spectrum, this is the place to start.
First install TransferMatrix.jl by
typing `]` from the Julia REPL to enter package mode,
then enter

```
pkg> add TransferMatrix
```

## Quarter-wave mirror

Let's make a simple quarter-wave mirror, or
[distributed bragg reflector](https://en.wikipedia.org/wiki/Distributed_Bragg_reflector) (DBR). We will do this via alternating
layers of titanium dioxide (n = 2.13) and silica (n = 1.46) optimized
for a wavelength of 630 nm.
We'll make three periods of these two layers, with light incident from air.
The refractive indices come from [RefractiveIndex.jl](https://github.com/stillyslalom/RefractiveIndex.jl),
which loads any page of the [refractiveindex.info](https://refractiveindex.info) database.
This 4x4 transfer matrix method simultaneously calculates
the transmittance and reflectance for s-polarized and p-polarized 
radiation.
(We are using the powerful plotting library [Makie.jl](https://makie.juliaplots.org/) to produce the figures.)


```@example dbr
using TransferMatrix
using CairoMakie
using RefractiveIndex

n_air = RefractiveMaterial("other", "air", "Ciddor")
n_tio2 = RefractiveMaterial("main", "TiO2", "Sarkar")
n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")

λ_0 = 0.63  # μm
t_tio2 = λ_0 / (4 * n_tio2(λ_0))
t_sio2 = λ_0 / (4 * n_sio2(λ_0))

air = Layer(n_air, 0.1)
tio2 = Layer(n_tio2, t_tio2)
sio2 = Layer(n_sio2, t_sio2)

unit = [tio2, sio2]
periods = 3
layers = [air, repeat(unit, periods)...]

λs = 0.4:0.002:1.0
Rpp = [transfer(λ, layers).Rpp for λ in λs]

f, ax, l = lines(λs .* 1e3, Rpp, label = "3 periods")
ax.xlabel = "Wavelength (nm)"
ax.ylabel = "Reflectance"

f
```

A stack prints as the calls that build it:

```@example dbr
layers
```

`Layer` is parametric (`Layer{F,Mf,T}`, with `F` the type of the dispersion
function), so annotate collections as `AbstractVector{<:Layer}` rather than
`Vector{Layer}`. With RefractiveIndex.jl 0.6 or later, every layer built from a
`RefractiveMaterial` has the same type, so a stack of them is a concretely typed
vector, which `transfer` handles fastest.

Now let's try a few more periods and plot them all together
to see how the reflectance changes with increasing number of layers.
Notice that we are adding new layers directly to the structure and
not creating a new structure.

```@example dbr
nperiods = 6

for i in 1:nperiods
    push!(layers, tio2, sio2)
    if i % 3 == 0
        Rpp = [transfer(λ, layers).Rpp for λ in λs]
        lines!(ax, λs .* 1e3, Rpp, label = "$(i + 3) periods")
    end
end

axislegend(ax)
f
```

## Physics Validation

When developing or debugging, enable physics validation to catch numerical issues early:

```julia
result = transfer(λ, layers; validate=true)
```

With `validate=true`, the function checks:
- **Bounds**: 0 ≤ R, T ≤ 1 (catches NaN, negative values, numerical instability)
- **Energy conservation**: R + T ≈ 1 for non-absorbing media
- **Absorption bound**: R + T ≤ 1 for absorbing media

Warnings are issued for any violations, helping you identify problems with layer definitions or edge cases in your simulation.

## Optional units (Unitful.jl)

By default every length is a bare number in micrometers. Load `Unitful` to write
quantities in any unit; they are normalized to μm internally:

```julia
using TransferMatrix, Unitful

layer = Layer(n_film, 100u"nm")          # stored as 0.1 μm
transfer(1550u"nm", [air, layer, sub])   # same as transfer(1.55, ...)
```

The wavelength argument also accepts a wavenumber, frequency, or photon energy:

```julia
transfer(6452u"cm^-1", layers)   # spectroscopic wavenumber ν̃ = 1/λ
transfer(193u"THz",    layers)   # frequency  λ = c/f
transfer(0.8u"eV",     layers)   # photon energy λ = hc/E
```

The incidence angle `θ` accepts angle units too, so you can write degrees
directly instead of converting:

```julia
transfer(1.55, layers; θ=45u"°")        # same as θ=deg2rad(45)
sweep_angle(λs, [0u"°", 30u"°"], layers)
```

Without `using Unitful`, the package behaves exactly as before with no extra
dependency (`θ` is plain radians, e.g. `θ=deg2rad(45)`).
