# Vibrational polaritons: a Lorentz absorber (ν₀ = 2000 cm⁻¹) inside a TiO₂/SiO₂ DBR
# cavity tuned slightly red of ν₀. Sweeping the angle tunes the cavity mode through
# ν₀, and the transmittance map shows the upper/lower polariton anticrossing.

using Peaks
using RefractiveIndex
using TransferMatrix
using Unitful
using CairoMakie

# First angle at which the two transmission peaks are equally high (zero detuning)
function find_resonance(spectra, atol=1e-3)
    for i in axes(spectra, 1)
        pks, vals = findmaxima(spectra[i, :])
        if length(pks) == 2 && isapprox(vals[1], vals[2], atol=atol)
            return i, pks
        end
    end
end

n_air = RefractiveMaterial("other", "air", "Ciddor"; extrapolate=true)  # Ciddor is fitted to 0.23–1.69 μm
n_tio2 = RefractiveMaterial("main", "TiO2", "Kischkat")
n_sio2 = RefractiveMaterial("main", "SiO2", "Kischkat")

# Absorber: ε(ν) = n_bg² + A / (ν₀² − ν² − iΓν) with A = Δε ν₀²
λ_0 = 5.0
ν_0 = 10^4 / λ_0  # cm⁻¹
n_bg = 1.4
A_0 = 3000.0      # cm⁻²
Γ_0 = 5.0         # cm⁻¹
n_absorber = lorentz(ν_0 * u"cm^-1", A_0 / ν_0^2, Γ_0 * u"cm^-1"; ε_inf = n_bg^2)

# Quarter-wave mirrors; the cavity is 0.1 μm longer than one wave so it starts red of ν₀
t_tio2 = λ_0 / (4 * n_tio2(λ_0))
t_sio2 = λ_0 / (4 * n_sio2(λ_0))
t_cav = λ_0 / n_bg + 0.1

air = Layer(n_air, 2.0)
tio2 = Layer(n_tio2, t_tio2)
sio2 = Layer(n_sio2, t_sio2)
absorber = Layer(n_absorber, t_cav)

nperiods = 6
unit = [tio2, sio2]
layers = [air, repeat(unit, nperiods)..., absorber, repeat(reverse(unit), nperiods)..., air]

λs = range(4.8, 5.2, length = 500)
νs = 10^4 ./ λs
θs = range(0, 30, length = 400)

res = sweep_angle(λs, deg2rad.(θs), layers)   # res.Tpp[θ index, λ index]
θ_idx, peaks = find_resonance(res.Tpp)
T_plot = res.Tpp[θ_idx, :]
θ_plot = θs[θ_idx]

# λs increases, so the first peak is the upper polariton (higher ν)
ν_up, ν_lp = νs[peaks[1]], νs[peaks[2]]
field_up = efield(λs[peaks[1]], layers; θ = deg2rad(θ_plot))
field_lp = efield(λs[peaks[2]], layers; θ = deg2rad(θ_plot))

fig = Figure(size = (900, 450))

ax1 = Axis(fig[1, 1],
    title = "Polariton dispersion",
    xlabel = "Incidence angle (°)",
    ylabel = "Frequency (cm⁻¹)",
)
heatmap!(θs, νs, res.Tpp, colormap = :deep)
hlines!(ν_0, color = :firebrick3, linestyle = :dash, linewidth = 2)
text!(19, 2000, text = "ν₀ = 2000 cm⁻¹", color = :black, fontsize = 18)

ax2 = Axis(fig[1, 2],
    title = "Normal mode splitting at θ ≈ $(round(Int, θ_plot))°",
    xlabel = "Frequency (cm⁻¹)",
    ylabel = "Transmittance",
)
lines!(νs, T_plot)
text!(ν_lp, 0.013, text = "LP", color = :black, fontsize = 18)
text!(ν_up, 0.013, text = "UP", color = :black, fontsize = 18)

outpath = joinpath(@__DIR__, "..", "docs", "src", "assets", "examples", "polariton_dispersion.png")
mkpath(dirname(outpath))
save(outpath, fig)
println("saved ", outpath)

# Field of each polariton at the zero-detuning angle, over the index profile
f = Figure(size = (450, 500))

ax1 = Axis(f[1, 1], title = "Electric field penetration in DBR", ylabel = "Re Ex")
lines!(field_lp.z, real(field_lp.p[1, :]), label = "LP")
lines!(field_up.z, real(field_up.p[1, :]), label = "UP")
hlines!(0, color = :black, linestyle = :dash, linewidth = 0.5)

ns = [real(first(get_refractive_indices(layer, λ_0))) for layer in layers]
bounds = [-layers[1].thickness, field_up.boundaries..., field_up.boundaries[end] + layers[end].thickness]
ax2 = Axis(f[2, 1],
    xlabel = "z (μm)",
    ylabel = "Refractive index",
    yticks = round.(unique(ns[2:3]), digits = 2),
)
stairs!(ax2, bounds, [ns[1]; ns], color = :black, linewidth = 0.5)

axislegend(ax1)
linkxaxes!(ax1, ax2)
hidexdecorations!(ax1, grid = false)
rowgap!(f.layout, 1, 0)

save(joinpath(@__DIR__, "polariton_field.png"), f)
