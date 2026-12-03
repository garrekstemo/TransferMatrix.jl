# DBR microcavity: a half-wave air spacer between two 6-period TiO₂/SiO₂ mirrors
# (λ₀ = 1 μm). Transmittance spectrum, the field at λ₀ and the index profile.

using RefractiveIndex
using TransferMatrix
using CairoMakie

n_air = RefractiveMaterial("other", "air", "Ciddor")
n_tio2 = RefractiveMaterial("main", "TiO2", "Sarkar")
n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")

λ_0 = 1.0   # μm
t_tio2 = λ_0 / (4 * n_tio2(λ_0))
t_sio2 = λ_0 / (4 * n_sio2(λ_0))
t_middle = λ_0 / 2

air = Layer(n_air, t_middle)
tio2 = Layer(n_tio2, t_tio2)
sio2 = Layer(n_sio2, t_sio2)
dbr_unit = [tio2, sio2]
nperiods = 6
layers = [air, repeat(dbr_unit, nperiods)..., air, repeat(reverse(dbr_unit), nperiods)..., air]

λs = 0.85:0.001:1.2
νs = 10^4 ./ λs
results = [transfer(λ, layers) for λ in λs]
Tpp = [r.Tpp for r in results]
Rpp = [r.Rpp for r in results]

field = efield(λ_0, layers)
ns = [real(first(get_refractive_indices(layer, λ_0))) for layer in layers]
bounds = [-layers[1].thickness, field.boundaries..., field.boundaries[end] + layers[end].thickness]
pushfirst!(ns, ns[1])  # stairs! takes the value left of each step


fig = Figure(size = (450, 800))

Label(fig[0, :], "TiO₂ / SiO₂ DBR microcavity (6 periods/mirror)", fontsize = 18)

ax1 = Axis(fig[1, 1], xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmittance / Reflectance",
            yticks = LinearTicks(5),
            xticks = LinearTicks(5),
)
lines!(νs, Tpp, label = "T")
lines!(νs, Rpp, label = "R")


# Electric field profile
ax2 = Axis(fig[2, 1], xlabel = "z position (μm)", ylabel = "Re Ex",
    title = "Field at λ = $(λ_0) μm")

lines!(field.z, real(field.p[1, :]))

# Refractive index profile
ax3 = Axis(fig[3, 1], xlabel = "z position (μm)", ylabel = "Refractive index",
    xticks = 0:5,
    yticks = round.(unique(ns), digits=2),
)
stairs!(bounds, ns, color = :gray40)

axislegend(ax1)
linkxaxes!(ax2, ax3)
rowgap!(fig.layout, 2, 0.0)
hidexdecorations!(ax2, grid = false)

outpath = joinpath(@__DIR__, "..", "docs", "src", "assets", "examples", "dbr_cavity.png")
mkpath(dirname(outpath))
save(outpath, fig)
println("saved ", outpath)
