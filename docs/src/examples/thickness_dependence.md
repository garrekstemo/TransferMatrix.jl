# Thickness Dependence

When the thickness of a cavity layer is continuously tuned, the cavity photon mode shifts in frequency because the round-trip phase condition changes. If the cavity contains a dispersive absorber (as in the [polariton dispersion example](polariton_dispersion.md)), the photon mode sweeps through the molecular resonance and the resulting heatmap traces the avoided-crossing anticrossing as a function of layer thickness rather than angle. `sweep_thickness` automates this scan: it replaces the thickness of one layer index across a range while holding everything else fixed.

![Thickness dependence](../assets/examples/thickness_dependence.png)

The key construction:

```julia
# Lorentz absorber at 2000 cm⁻¹ (see the polariton dispersion example)
absorber = Layer(lorentz(2000u"cm^-1", 2000 / 2000^2, 10u"cm^-1"; ε_inf = 1.4^2), t_cav)

nperiods = 4
unit = [tio2, sio2]
layers = [air, repeat(unit, nperiods)..., absorber, repeat(reverse(unit), nperiods)..., air]

# Sweep the absorber layer (index 10 in this stack) over a range of thicknesses
thicknesses = range(0.2, 2.0, length = 200)
res = sweep_thickness(λs, thicknesses, layers, 10)   # res.Tpp[thickness index, λ index]
```

The full runnable script is [`examples/thickness_dependence.jl`](https://github.com/garrekstemo/TransferMatrix.jl/blob/main/examples/thickness_dependence.jl).
