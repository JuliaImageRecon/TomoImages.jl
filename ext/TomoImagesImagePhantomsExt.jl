# Phantoms of ImagePhantoms.jl on grid geometries: the objects are evaluated at the positions of the
# voxels, so rotated grids and slices work as well as axis-aligned grids.
module TomoImagesImagePhantomsExt

using TomoImages, ImagePhantoms, StaticArrays

# the number of dimensions of an object
objectdims(::ImagePhantoms.Object{S,D}) where {S,D} = D

"""
    phantom(g::GridGeometry, objects; oversample=1, T=eltype of the object values, at least Float32)

The phantom of `objects`, 2D or 3D objects of ImagePhantoms.jl, as a [`TomoImage`](@ref) on `g`.
The objects need as many dimensions as the space of `g`. Every voxel takes the value at its center.
With `oversample > 1`, it takes the mean over `oversample^N` points spread evenly over its
[`voxelsize`](@ref) along each index axis, also on rotated grids. Along an axis with voxel size 0
the points do not spread. Throws an `ArgumentError` for objects of another dimension and for
`oversample < 1`.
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
  # the points in world coordinates relative to the voxel center: over the voxel size, not the spacing
  D, v = TomoImages.direction(g), voxelsize(g)
  shifts = map(o -> D * (v .* SVector{N}(o)), offsets)
  data = map(CartesianIndices(size(g))) do i
    c = index_to_world(g, Tuple(i))
    T(sum(d -> f((c + d)...), shifts) / length(shifts))
  end
  TomoImage(data, g)
end

end
