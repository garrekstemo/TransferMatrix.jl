# Fabry-Pérot cavity: two 10 nm Au mirrors around a half-wave air gap (λ₀ = 5 μm).
# Transmittance spectrum at normal incidence and the field at the first resonance.

using RefractiveIndex
using TransferMatrix
using CairoMakie

n_au = RefractiveMaterial("main", "Au", "Rakic-LD")
n_air = RefractiveMaterial("other", "air", "Ciddor"; extrapolate=true)  # Ciddor is fitted to 0.23–1.69 μm

λ_0 = 5.0
air = Layer(n_air, λ_0 / 2)
au = Layer(n_au, 0.01)
layers = [air, au, air, au, air]

λs = range(2.0, 6.0, length = 500)
νs = 10^4 ./ λs

results = [transfer(λ, layers) for λ in λs]
Tpp = [r.Tpp for r in results]
Rpp = [r.Rpp for r in results]

λ_min = findfirst(λs .> 4.9)
λ_max = findfirst(λs .> 5.5)
peak = findmax(Tpp[λ_min:λ_max])[2] + λ_min - 1
λ = λs[peak]

field = efield(λ, layers)


fig = Figure(size = (450, 600))

ax1 = Axis(fig[1, 1],
    title = "Fabry-Pérot Cavity",
    xlabel = "Wavenumber (cm⁻¹)",
    ylabel = "Transmittance / Reflectance",
    yticks = LinearTicks(5),
    xticks = LinearTicks(10),
)
lines!(νs, Tpp, label = "T")
lines!(νs, Rpp, label = "R")
scatter!(
    10^4 / λs[peak],
    Tpp[peak],
    color = :red,
    markersize = 10
)

ax2 = Axis(fig[2, 1],
    title = "Electric Field at λ = $(round(Int, λ * 1e3)) nm",
    xlabel = "z position (nm)",
    ylabel = "Re Ex",
)

lines!(field.z .* 1e3, real(field.p[1, :]))
vlines!(field.boundaries .* 1e3, color = :black, linestyle = :dash)

axislegend(ax1, position = :rc)

outpath = joinpath(@__DIR__, "..", "docs", "src", "assets", "examples", "fabry-perot.png")
mkpath(dirname(outpath))
save(outpath, fig)
println("saved ", outpath)
