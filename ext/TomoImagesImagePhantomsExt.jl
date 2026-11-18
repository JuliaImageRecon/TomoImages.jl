# Phantoms of ImagePhantoms.jl on grid geometries: the objects are evaluated at the positions of the
# voxels, so rotated grids and slices work as well as axis-aligned grids.
module TomoImagesImagePhantomsExt

using TomoImages, ImagePhantoms

# the number of dimensions of an object
objectdims(::ImagePhantoms.Object{S,D}) where {S,D} = D

"""
    phantom(g::GridGeometry, objects; oversample=1, T)

The phantom of `objects` (2D or 3D objects of ImagePhantoms.jl, matching the number of world
dimensions of `g`) as a [`TomoImage`](@ref) on `g`. Every voxel takes the value at its center, or
with `oversample > 1` the mean over `oversample^N` points spread evenly over the voxel along its
index axes, which also holds for rotated grids. The element type `T` defaults to that of the
object values, at least `Float32`.
"""
function ImagePhantoms.phantom(g::GridGeometry{N,W}, objects::Array{<:ImagePhantoms.Object};
                               oversample::Integer=1,
                               T::Type=typeof(1.0f0 * oneunit(promote_type(eltype.(objects)...)))) where {N,W}
  all(ob -> objectdims(ob) == W, objects) ||
    throw(ArgumentError("the objects need as many dimensions as the space of the grid ($W)"))
  oversample >= 1 || throw(ArgumentError("oversample must be at least 1, got $oversample"))
  f = phantom(objects)
  sub = ((1:oversample) .- (oversample + 1) / 2) ./ oversample
  offsets = vec(collect(Iterators.product(ntuple(_ -> sub, N)...)))
  data = map(CartesianIndices(size(g))) do i
    T(sum(o -> f(index_to_world(g, Tuple(i) .+ o)...), offsets) / length(offsets))
  end
  TomoImage(data, g)
end

end
