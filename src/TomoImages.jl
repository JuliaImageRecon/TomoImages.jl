"""
    TomoImages

Images that know where they are in space: grid geometries with an origin, a spacing, a direction and
a named coordinate space; images on such grids with named dimensions; transforms between
spaces; and resampling from one grid onto another, on CPUs and GPUs.
"""
module TomoImages

using LinearAlgebra, StaticArrays
using Adapt
using KernelAbstractions
import Interpolations

const KA = KernelAbstractions

export AbstractSpace, DefaultSpace, LPS, RAS
export AbstractGeometry, GridGeometry, spacing, voxelsize, space, affine, index_to_world,
       world_to_index, fov, fov_center, axiscoords
export AbstractSpatialTransform, AffineTransform, source, target, transform_between, transform_geometry
export GridAxis, NumericAxis, CategoricalAxis
export AbstractTomoImage, TomoImage, geometry, meta, selectvalue
export AbstractResampler, NearestResampler, LinearResampler, BSplineResampler, resample

public spacename, worlddims, origin, direction, subgrid, compose, checkspaces, support_mask
public dims, griddims, unit, indexof
public resample!, default_resampler, supports, resample_eltype, IndexMap, index_map

include("spaces/spaces.jl")
include("geometry/geometry.jl")
include("transforms/transforms.jl")
include("images/images.jl")
include("resampling/resampling.jl")

"""
    support_mask(ig; space=DefaultSpace())

The support mask of an image grid of another package as a [`TomoImage`](@ref) of `Bool` on its
grid geometry: the voxels that are reconstructed. With ImageGeoms.jl loaded, for an `ImageGeom`.
"""
function support_mask end

end
