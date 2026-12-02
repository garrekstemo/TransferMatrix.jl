using Peaks
using RefractiveIndex
using TransferMatrix
using CairoMakie

function dielectric_real(ω, p)
    A, ω_0, Γ = p
    return @. A * (ω_0^2 - ω^2) / ((ω^2 - ω_0^2)^2 + (Γ * ω)^2)
end

function dielectric_imag(ω, p)
    A, ω_0, Γ = p
    return @. A * Γ * ω / ((ω^2 - ω_0^2)^2 + (Γ * ω)^2)
end

function find_resonance(spectra, atol=1e-3)
    for i in eachindex(spectra)
        pks, vals = findmaxima(spectra[i, :])
        if length(pks) == 2 && isapprox(vals[1], vals[2], atol=atol)
            return i, pks
        end
    end
end

function draw_index_profile(ax, indices, thicknesses)
    prev_x = 0
    prev_n = indices[1]
    for (i, n) in enumerate(indices)
        current_x = sum(thicknesses[1:i])
        lines!(ax, [prev_x, current_x], [n, n], color = :black, linewidth = 0.5)
        if i > 1
            lines!(ax, [prev_x, prev_x], [prev_n, n], color = :black, linewidth = 0.5)
        end
        prev_x = current_x
        prev_n = n
    end
end

n_air = RefractiveMaterial("other", "air", "Ciddor"; extrapolate=true)  # Ciddor's formula is fitted to 0.23–1.69 µm
n_tio2 = RefractiveMaterial("main", "TiO2", "Kischkat")
n_sio2 = RefractiveMaterial("main", "SiO2", "Kischkat")

λ_0 = 5.0
λs = range(4.8, 5.2, length = 500)
νs = 10^4 ./ λs
θs = range(0, 30, length = 400)

# absorbing material
n_bg = 1.4
A_0 = 3000.0
ν_0 = 10^4 / λ_0  # cm^-1
Γ_0 = 5
p0 = [A_0, ν_0, Γ_0]
ε1 = dielectric_real(νs, p0) .+ n_bg^2
ε2 = dielectric_imag(νs, p0)
n_medium = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
k_medium = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)

# dbr layers
t_tio2 = λ_0 / (4 * n_tio2(λ_0))
t_sio2 = λ_0 / (4 * n_sio2(λ_0))
t_cav = 1 * λ_0  / n_bg + 0.1  # Slightly offset the cavity length to get negative detuning

air = Layer(n_air, 2.0)
tio2 = Layer(n_tio2, t_tio2)
sio2 = Layer(n_sio2, t_sio2)
absorber = Layer(λs, n_medium, k_medium, t_cav)

nperiods = 6
unit = [tio2, sio2]
layers = [air, repeat(unit, nperiods)..., absorber, repeat(reverse(unit), nperiods)..., air]

res = sweep_angle(λs, deg2rad.(θs), layers)
θ_idx, peaks = find_resonance(res.Tpp)
T_plot = res.Tpp[θ_idx, :]
θ_plot = θs[θ_idx]

field1 = efield(λs[peaks[1]], layers)
field2 = efield(λs[peaks[2]], layers)

# νs is decreasing (λs increasing), so peaks[1] < peaks[2] in index → peaks[1] is higher ν (UP), peaks[2] is lower ν (LP)
ν_up = νs[peaks[1]]
ν_lp = νs[peaks[2]]

fig = Figure(size = (900, 450))

ax1 = Axis(fig[1, 1],
    title = "Polariton dispersion",
    xlabel = "Incidence angle (°)",
    ylabel = "Frequency (cm⁻¹)",
)
heatmap!(θs, νs, res.Tpp, colormap = :deep)
hlines!(ν_0, color = :firebrick3, linestyle = :dash, linewidth = 2)
text!(
    19,
    2000,
    text="ν₀ = 2000 cm⁻¹",
    color = :black,
    fontsize=18,
)

ax2 = Axis(fig[1, 2],
    title = "Normal mode splitting at θ ≈ $(round(Int, θ_plot))°",
    xlabel = "Frequency (cm⁻¹)",
    ylabel = "Transmittance",
)
lines!(νs, T_plot)
text!(ν_lp, 0.013, text="LP", color = :black, fontsize=18)
text!(ν_up, 0.013, text="UP", color = :black, fontsize=18)

outpath = joinpath(@__DIR__, "..", "docs", "src", "assets", "examples", "polariton_dispersion.png")
mkpath(dirname(outpath))
save(outpath, fig)
println("saved ", outpath)

f = Figure(size = (450, 500))

ax1 = Axis(f[1, 1],
    title = "Electric field penetration in DBR",
    ylabel = "Photon field",
)
lines!(field1.z .* 1e3, real(field1.p[1, :]), label = "LP")
lines!(field2.z .* 1e3, real(field2.p[1, :]), label = "UP")
hlines!(0, color = :black, linestyle = :dash, linewidth = 0.5)

n1 = round(real(sio2.dispersion(λ_0)), digits=2)
n2 = round(real(tio2.dispersion(λ_0)), digits=2)

ax2 = Axis(f[2, 1],
    xlabel = "Distance (μm)",
    ylabel = "Refractive index",
    yticks = [n1, n2],
)

# Draw DBR cavity structure
refractive_indices = [real(layer.dispersion(λ_0)) for layer in layers[2:end-1]]
thicknesses = [layer.thickness for layer in layers[2:end-1]]

draw_index_profile(ax2, refractive_indices, thicknesses)

axislegend(ax1)
hidexdecorations!(ax1)
hideydecorations!(ax1, label = false, ticks = false, ticklabels = false)
hidexdecorations!(ax2, label = false, ticks = false, ticklabels = false)
hideydecorations!(ax2, label = false, ticks = false, ticklabels = false)

rowgap!(f.layout, 1, 0)

f
