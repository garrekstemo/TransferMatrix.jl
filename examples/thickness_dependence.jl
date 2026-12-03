# Thickness tuning of a vibrational-polariton cavity: the same Lorentz absorber
# (ν₀ = 2000 cm⁻¹) between 4-period TiO₂/SiO₂ mirrors. Sweeping the absorber
# thickness tunes the cavity mode through ν₀ and traces the anticrossing.

using RefractiveIndex
using TransferMatrix
using Unitful
using CairoMakie

n_air = RefractiveMaterial("other", "air", "Ciddor"; extrapolate=true)  # Ciddor is fitted to 0.23–1.69 μm
n_tio2 = RefractiveMaterial("main", "TiO2", "Kischkat")
n_sio2 = RefractiveMaterial("main", "SiO2", "Kischkat")

# Absorber: ε(ν) = n_bg² + A / (ν₀² − ν² − iΓν) with A = Δε ν₀²
λ_0 = 5.0
ν_0 = 10^4 / λ_0  # cm⁻¹
n_bg = 1.4
A_0 = 2000.0      # cm⁻²
Γ_0 = 10.0        # cm⁻¹
n_absorber = lorentz(ν_0 * u"cm^-1", A_0 / ν_0^2, Γ_0 * u"cm^-1"; ε_inf = n_bg^2)

t_tio2 = λ_0 / (4 * n_tio2(λ_0))
t_sio2 = λ_0 / (4 * n_sio2(λ_0))
t_cav = λ_0 / n_bg + 0.1

air = Layer(n_air, 2.0)
tio2 = Layer(n_tio2, t_tio2)
sio2 = Layer(n_sio2, t_sio2)
absorber = Layer(n_absorber, t_cav)

nperiods = 4
unit = [tio2, sio2]
layers = [air, repeat(unit, nperiods)..., absorber, repeat(reverse(unit), nperiods)..., air]
i_absorber = findfirst(==(absorber), layers)   # layer 10

λs = range(4.8, 5.2, length = 100)
νs = 10^4 ./ λs
thicknesses = range(0.2, 2.0, length = 200)
res = sweep_thickness(λs, thicknesses, layers, i_absorber)   # res.Tpp[thickness index, λ index]

fig = Figure()
ax = Axis(fig[1, 1],
    xlabel = "Absorber thickness (μm)",
    ylabel = "Frequency (cm⁻¹)",
)
heatmap!(thicknesses, νs, res.Tpp, colormap = :deep)

outpath = joinpath(@__DIR__, "..", "docs", "src", "assets", "examples", "thickness_dependence.png")
mkpath(dirname(outpath))
save(outpath, fig)
println("saved ", outpath)
