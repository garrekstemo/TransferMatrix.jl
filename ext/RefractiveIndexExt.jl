module RefractiveIndexExt

using TransferMatrix
using RefractiveIndex
import TransferMatrix: refractive_index

# Complex index n(λ) + i·k(λ) of a RefractiveIndex.jl material. It is a callable struct
# rather than a closure so that it prints as its material, and subtypes Function so that
# methods such as `Sheet(n::Function, d)` accept it. Every material gets the same type,
# branching on `has_extinction` inside it. RefractiveIndex 0.6 has a single concrete
# `RefractiveMaterial` type, so Layers built from any materials share one type and a
# stack is a concretely typed Vector.
struct MaterialIndex{M<:RefractiveMaterial} <: Function
    material::M
    has_extinction::Bool
end

(n::MaterialIndex)(λ) = RefractiveIndex.dispersion(n.material, λ) +
                        im * (n.has_extinction ? RefractiveIndex.extinction(n.material, λ) : 0.0)

# Extinction-data availability is probed once here, not in the spectral inner loop:
# an ArgumentError means the material has no k data; any other error means k exists
# but the probe wavelength was out of range.
function refractive_index(material::RefractiveMaterial)
    has_extinction = try
        RefractiveIndex.extinction(material, 1.0)
        true
    catch e
        e isa ArgumentError ? false : true
    end
    return MaterialIndex(material, has_extinction)
end

# RefractiveIndex 0.6 prints a material as its constructor call. 0.5 prints every field,
# so print its one-line summary instead.
const SHOWS_CONSTRUCTOR = pkgversion(RefractiveIndex) >= v"0.6"
show_material(io::IO, m) = SHOWS_CONSTRUCTOR ? show(io, m) : show(io, MIME"text/plain"(), m)

function Base.show(io::IO, n::MaterialIndex)
    print(io, "refractive_index(")
    show_material(io, n.material)
    print(io, ")")
end
Base.show(io::IO, ::MIME"text/plain", n::MaterialIndex) = show(io, n)

# A Layer prints the material it was built from: `Layer(RefractiveMaterial(...), 0.1)`.
TransferMatrix._show_index(io::IO, n::MaterialIndex) = show_material(io, n.material)

# Convenience constructors that funnel a material through `refractive_index`. Each
# extends a TransferMatrix-owned function (no type piracy) and is strictly more
# specific than its core fallback, so it is selected without ambiguity.
TransferMatrix.Layer(material::RefractiveMaterial, thickness::Real; mu=nothing) =
    TransferMatrix.Layer(TransferMatrix._index_fn(material), thickness; mu=mu)

TransferMatrix._index_fn(m::RefractiveMaterial) = refractive_index(m)

TransferMatrix.Sheet(material::RefractiveMaterial, d::Real) =
    TransferMatrix._diagonal_sheet(TransferMatrix._sigma_from_index(refractive_index(material), d))

end # module
