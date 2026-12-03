# Vibrational Polariton Dispersion

When a molecular vibration strongly couples to a cavity photon mode, the system eigenstates hybridize into upper (UP) and lower (LP) polariton branches separated by the vacuum Rabi splitting. By varying the angle of incidence the photon mode is tuned through the molecular resonance, and `sweep_angle` maps the resulting anticrossing in a transmittance heatmap. This is the same `sweep_angle` workflow as the [Bloch surface wave example](bloch_surface_wave.md), but the physics is qualitatively different: instead of a single sharp surface-mode dip threading the stopband, here two coupled branches repel around the bare resonance frequency.

**Dispersive layer construction.** The absorbing cavity material is a single Lorentz oscillator on a background index, ε(ν) = n_bg² + A / (ν₀² − ν² − iΓν), built with the [`lorentz`](@ref) model. With Unitful loaded, its frequencies can be given in cm⁻¹, and the oscillator strength is Δε = A / ν₀²:

```julia
using Unitful

ν_0 = 2000.0   # cm⁻¹
A_0 = 3000.0   # cm⁻²
Γ_0 = 5.0      # cm⁻¹
n_absorber = lorentz(ν_0 * u"cm^-1", A_0 / ν_0^2, Γ_0 * u"cm^-1"; ε_inf = 1.4^2)
absorber = Layer(n_absorber, t_cav)
```

The same absorber is used in the [thickness dependence example](thickness_dependence.md).

![Vibrational polariton dispersion](../assets/examples/polariton_dispersion.png)

The key construction:

```julia
# DBR mirrors around the dispersive cavity layer
nperiods = 6
unit = [tio2, sio2]
layers = [air, repeat(unit, nperiods)..., absorber, repeat(reverse(unit), nperiods)..., air]

# Angle-resolved transmittance heatmap reveals UP/LP anticrossing
θs = range(0, 30, length = 400)
res = sweep_angle(λs, deg2rad.(θs), layers)
```

The full runnable script is [`examples/polariton_dispersion.jl`](https://github.com/garrekstemo/TransferMatrix.jl/blob/main/examples/polariton_dispersion.jl).
