# Fabry–Pérot Cavity

A Fabry–Pérot cavity is formed by two partially reflective mirrors separated by a resonant spacer. When the round-trip phase accumulates to a multiple of 2π, light builds up resonantly and transmittance peaks sharply. Here, two thin gold films sandwich a half-wave air spacer, creating a mid-infrared cavity resonance near the design wavelength. The electric field profile at the resonance peak reveals the standing-wave enhancement inside the spacer.

![Fabry–Pérot cavity](../assets/examples/fabry-perot.png)

The key construction:

```julia
n_au  = RefractiveMaterial("main", "Au", "Rakic-LD")
n_air = RefractiveMaterial("other", "air", "Ciddor"; extrapolate=true)  # Ciddor is fitted to 0.23–1.69 μm

λ_0 = 5.0                      # design wavelength (μm)
air = Layer(n_air, λ_0 / 2)    # half-wave spacer
au  = Layer(n_au, 0.01)        # 10 nm mirrors
layers = [air, au, air, au, air]

λs = range(2.0, 6.0, length = 500)
results = [transfer(λ, layers) for λ in λs]
Tpp = [r.Tpp for r in results]

field = efield(λ_res, layers)   # λ_res: wavelength of the first transmission peak
```

RefractiveIndex.jl evaluates a dispersion formula only inside the range it was
fitted to and throws a `DomainError` outside it. Ciddor's formula for air covers
0.23–1.69 μm, so the air here is built with `extrapolate=true`, which evaluates the
formula anyway (n ≈ 1.00027 at 5 μm).

The full runnable script is [`examples/fabry-perot.jl`](https://github.com/garrekstemo/TransferMatrix.jl/blob/main/examples/fabry-perot.jl).
