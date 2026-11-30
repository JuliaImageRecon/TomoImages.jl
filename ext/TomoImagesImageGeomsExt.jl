# Conversion between the image grids of ImageGeoms.jl and grid geometries. ImageGeoms places voxel
# i of a dimension with n voxels, spacing delta and offset o at ((i - 1) - ((n - 1)/2 + o)) * delta
# (ImageGeoms `axis`); a negative delta becomes a flipped direction column here.
module TomoImagesImageGeomsExt

using TomoImages, ImageGeoms, LinearAlgebra

# lengths with a unit (Unitful) become plain numbers in that unit
strip_unit(x) = x / oneunit(x)

"""
    GridGeometry(ig::ImageGeom; space=DefaultSpace())

The grid geometry of the voxels of `ig` (from ImageGeoms.jl): the same positions, with a negative
spacing of `ig` as a flipped direction column. Spacings and positions with a unit become plain
numbers in that unit. The support mask of `ig` is not part of a grid geometry; see
[`TomoImages.support_mask`](@ref).
"""
function TomoImages.GridGeometry(ig::ImageGeom{D}; space=DefaultSpace()) where {D}
  deltas = map(strip_unit, ig.deltas)
  origin = ntuple(d -> strip_unit(first(ImageGeoms.axis(ig, d))), D)
  GridGeometry(ig.dims; spacing=abs.(deltas), origin, direction=Matrix(Diagonal(collect(sign.(deltas)))), space)
end

"""
    ImageGeom(g::GridGeometry; mask=trues(size(g)))

The `ImageGeom` of ImageGeoms.jl with the voxels of `g` and the support mask `mask`. The grid must
be a full grid of its space (`W == N`), with a diagonal direction of entries `±1` (axis-aligned,
possibly flipped), since an `ImageGeom` has no direction. An `ImageGeom` has no voxel size, so that
of `g` is not kept. ImageGeoms stores offsets in `Float32`. Throws an `ArgumentError` for other
grids and for a spacing of 0.
"""
function ImageGeoms.ImageGeom(g::GridGeometry{N,W}; mask=trues(size(g))) where {N,W}
  D = TomoImages.direction(g)
  (W == N && D == Diagonal(diag(D)) && all(x -> abs(x) == 1, diag(D))) ||
    throw(ArgumentError("an ImageGeom has no direction; the grid must be axis-aligned (a diagonal direction of ±1)"))
  all(>(0), spacing(g)) ||
    throw(ArgumentError("an ImageGeom needs a positive spacing along every index axis, got $(Tuple(spacing(g)))"))
  deltas = Tuple(spacing(g) .* diag(D))
  offsets = ntuple(d -> -TomoImages.origin(g)[d] / deltas[d] - (size(g, d) - 1) / 2, N)
  ImageGeom(size(g), deltas, offsets, mask)
end

TomoImages.support_mask(ig::ImageGeom; space=DefaultSpace()) = TomoImage(ig.mask, GridGeometry(ig; space))

end
