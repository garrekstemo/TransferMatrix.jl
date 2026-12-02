module RefractiveIndexExt

using TransferMatrix
using RefractiveIndex
import TransferMatrix: refractive_index

# Build a complex dispersion function n(λ) = n(λ) + i·k(λ) from a RefractiveIndex.jl
# material. Extinction-data availability is probed once here, not in the spectral
# inner loop: an ArgumentError means the material has no k data; any other error
# means k exists but the probe wavelength was out of range.
#
# Every material gets the same closure type, branching on `has_extinction` inside it.
# RefractiveIndex 0.6 has a single concrete `RefractiveMaterial` type, so Layers built
# from any materials share one type and a stack is a concretely typed Vector.
function refractive_index(material::RefractiveMaterial)
    has_extinction = try
        RefractiveIndex.extinction(material, 1.0)
        true
    catch e
        e isa ArgumentError ? false : true
    end
    return λ -> RefractiveIndex.dispersion(material, λ) +
                im * (has_extinction ? RefractiveIndex.extinction(material, λ) : 0.0)
end

# Convenience constructors that funnel a material through `refractive_index`. Each
# extends a TransferMatrix-owned function (no type piracy) and is strictly more
# specific than its core fallback, so it is selected without ambiguity.
TransferMatrix.Layer(material::RefractiveMaterial, thickness::Real; mu=nothing) =
    TransferMatrix.Layer(TransferMatrix._index_fn(material), thickness; mu=mu)

TransferMatrix._index_fn(m::RefractiveMaterial) = refractive_index(m)

TransferMatrix.Sheet(material::RefractiveMaterial, d::Real) =
    TransferMatrix._diagonal_sheet(TransferMatrix._sigma_from_index(refractive_index(material), d))

end # module
