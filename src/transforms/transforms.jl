"""
    AbstractSpatialTransform

Supertype of transforms: relations from positions in one space (its [`source`](@ref)) to
positions in another (its [`target`](@ref)). Every transform implements `source(t)` and `target(t)`.

* A transform of points, such as [`AffineTransform`](@ref), implements `t(x)` for a point `x`, and
  `inv(t)` where it has an inverse.
* An [`AbstractVaryingTransform`](@ref) holds one transform per entry of an image dimension and has
  no `t(x)`.

[`resample`](@ref) and [`TomoImages.compose`](@ref) accept both kinds; [`transform_geometry`](@ref)
takes an `AffineTransform`.

[`resample`](@ref) takes a transform from the space of the output grid to the space of the image it
reads.
"""
abstract type AbstractSpatialTransform end

"""
    AffineTransform(A, b; source, target)

The transform `x -> A * x + b` from positions in the space `source` to positions in the space
`target`. The spaces are part of the type, so that [`TomoImages.compose`](@ref) and
[`resample`](@ref) can check them. With `isbits` spaces the transform is `isbits`. `inv(t)` is the
transform from `target` back to `source`. Throws a `DimensionMismatch` if `A` is not `W × W` for a
`b` of length `W`.

# Example
```julia
# a rotation by 90 degrees about z and a shift of 120 mm along z, from LPS into the space of a scanner
t = AffineTransform([0 -1 0; 1 0 0; 0 0 1], [0, 0, 120]; source=LPS(), target=Scanner())
t([1.0, 0.0, 0.0])                          # [0, 1, 120]
```
"""
struct AffineTransform{W,T<:AbstractFloat,S,D,L} <: AbstractSpatialTransform
  A::SMatrix{W,W,T,L}
  b::SVector{W,T}
  source::S
  target::D
end

function AffineTransform(A::AbstractMatrix, b::AbstractVector; source, target)
  W = length(b)
  size(A) == (W, W) || throw(DimensionMismatch("A must be $W x $W for a shift of length $W, got $(size(A))"))
  T = float(promote_type(eltype(A), eltype(b)))
  AffineTransform{W,T,typeof(source),typeof(target),W * W}(SMatrix{W,W,T}(A), SVector{W,T}(b), source, target)
end

"""
    source(t)

The space a transform maps from.
"""
source(t::AffineTransform) = t.source

"""
    target(t)

The space a transform maps to.
"""
target(t::AffineTransform) = t.target

(t::AffineTransform{W,T})(x) where {W,T} = t.A * SVector{W,T}(Tuple(x)) + t.b

function Base.inv(t::AffineTransform{W,T}) where {W,T}
  Ai = inv(t.A)
  AffineTransform{W,T,typeof(t.target),typeof(t.source),W * W}(Ai, -(Ai * t.b), t.target, t.source)
end

"""
    checkspaces(expected, actual, what)

Throws an `ArgumentError` naming `what` if the spaces `expected` and `actual` differ.
"""
function checkspaces(expected, actual, what)
  expected == actual ||
    throw(ArgumentError("$what: expected space $(spacename(expected)), got $(spacename(actual))"))
  nothing
end

"""
    compose(t2, t1)

    t2 ∘ t1

The transform that applies `t1` and then `t2`: from `source(t1)` to `target(t2)`. Throws an
`ArgumentError` unless `target(t1) == source(t2)`. One of the two may be a [`TransformSeries`](@ref);
the result is then the series of the compositions with each of its transforms.
"""
function compose(t2::AffineTransform{W}, t1::AffineTransform{W}) where {W}
  checkspaces(target(t1), source(t2), "compose(t2, t1) needs the source of t2 to be the target of t1")
  A = t2.A * t1.A
  b = t2.A * t1.b + t2.b
  T = eltype(A)
  AffineTransform{W,T,typeof(t1.source),typeof(t2.target),W * W}(A, b, t1.source, t2.target)
end

# Base's composition operator, written without the Unicode character
(::typeof(getfield(Base, Symbol("\u2218"))))(t2::AffineTransform, t1::AffineTransform) = compose(t2, t1)

"""
    transform_between(from, to)

The transform between two spaces whose relation is fixed by convention: [`LPS`](@ref) to
[`RAS`](@ref) and back. Packages add methods for their own spaces, with acquisition metadata as an extra
argument where the relation depends on it: `transform_between(from, to, meta)`.
"""
function transform_between end

transform_between(s::LPS, t::RAS) = AffineTransform(Diagonal(SVector(-1.0, -1.0, 1.0)), zeros(3); source=s, target=t)
transform_between(s::RAS, t::LPS) = AffineTransform(Diagonal(SVector(-1.0, -1.0, 1.0)), zeros(3); source=s, target=t)

"""
    transform_geometry(g, t; eltype=eltype(g))

The geometry of the same voxels as `g`, written in the space `target(t)`. The voxels do not move;
only the coordinates they are described in change.

* The origin is mapped by `t`.
* The linear part `A` of `t` maps each direction column. The new direction column is that image
  scaled to length 1. The spacing and the voxel size along the index axis are multiplied by its
  length. Rotations and reflections keep them; a scaling scales them.
* The images of the direction columns must be orthogonal, so that the result is a grid. A shear is
  refused.

The result keeps the element type of `g`, whatever that of the transform (a transform between
conventions such as [`LPS`](@ref) to [`RAS`](@ref) is stored in `Float64`); the keyword `eltype`
chooses another. The geometry is computed in `Float64` and rounded once. Throws an `ArgumentError`
if the spaces do not fit, if the linear part maps an index axis to zero, or if the images of the
direction columns are not orthogonal (to within `64 * eps(Float32)` relative to their lengths).
"""
function transform_geometry(g::GridGeometry{N,W}, t::AffineTransform{W}; eltype=Base.eltype(g)) where {N,W}
  checkspaces(space(g), source(t), "transform_geometry needs a transform from the space of the grid")
  A, b = transform_parts(t, W)
  M = A * SMatrix{W,N,Float64}(direction(g))
  lengths = map(k -> sqrt(sum(abs2, M[:, k])), SVector{N}(1:N))
  all(>(0), lengths) ||
    throw(ArgumentError("transform_geometry needs a linear part that keeps every index axis, got $(Matrix(t.A))"))
  D = M ./ lengths'
  maximum(abs, D' * D - I) <= 64 * eps(Float32) ||
    throw(ArgumentError("transform_geometry needs a linear part that keeps the index axes orthogonal (no shear); " *
                        "the linear part of the transform is $(Matrix(t.A))"))
  GridGeometry(size(g); spacing=Tuple(spacing(g) .* lengths), voxelsize=Tuple(voxelsize(g) .* lengths),
               origin=A * SVector{W,Float64}(origin(g)) + b, direction=D, space=target(t), eltype)
end

"""
    AbstractVaryingTransform

Supertype of transforms that vary along a dimension of an image: one transform of points per entry
of that dimension, for example per frame when an object moves through a scanner. All of them map
from the same [`source`](@ref) to the same [`target`](@ref). A varying transform implements
`source(t)`, `target(t)`, `length(t)`, `t[k]` (the transform of entry `k`) and
[`TomoImages.seriesdim`](@ref)`(t)` (the name of the dimension). [`resample`](@ref) uses only these.
"""
abstract type AbstractVaryingTransform <: AbstractSpatialTransform end

"""
    seriesdim(t::AbstractVaryingTransform)

The name of the image dimension along which `t` varies.
"""
function seriesdim end

"""
    TransformSeries(transforms; dim=:time)

A varying transform given as a vector of transforms of points, one for every entry of the image
dimension `dim`. `inv(ts)` is the series of the inverses. Throws an `ArgumentError` for an empty
vector or for transforms between different spaces.

# Example
```julia
# a bed that moves 2 mm along z per frame, from the scanner into the space of the bed
ts = TransformSeries([AffineTransform(I(3), [0, 0, 2.0k]; source=Scanner(), target=Bed()) for k in 0:39])
resample(img, bed_grid, inv(ts))   # every frame of `img` (dimension `time`) at its place on the bed
```
"""
struct TransformSeries{T<:AbstractSpatialTransform} <: AbstractVaryingTransform
  transforms::Vector{T}
  dim::Symbol
  function TransformSeries(transforms::AbstractVector{T}; dim::Symbol=:time) where {T<:AbstractSpatialTransform}
    isempty(transforms) && throw(ArgumentError("a transform series needs at least one transform"))
    s, d = source(first(transforms)), target(first(transforms))
    all(t -> source(t) == s && target(t) == d, transforms) ||
      throw(ArgumentError("all transforms of a series need the same source and target spaces"))
    new{T}(Vector{T}(transforms), dim)
  end
end

seriesdim(ts::TransformSeries) = ts.dim
source(ts::TransformSeries) = source(first(ts.transforms))
target(ts::TransformSeries) = target(first(ts.transforms))
Base.length(ts::TransformSeries) = length(ts.transforms)
Base.getindex(ts::TransformSeries, k::Integer) = ts.transforms[k]
Base.inv(ts::TransformSeries) = TransformSeries(map(inv, ts.transforms); dim=ts.dim)
compose(t2::AffineTransform, ts::TransformSeries) = TransformSeries([compose(t2, t) for t in ts.transforms]; dim=ts.dim)
compose(ts::TransformSeries, t1::AffineTransform) = TransformSeries([compose(t, t1) for t in ts.transforms]; dim=ts.dim)
# Base's composition operator with a series, written without the Unicode character
(::typeof(getfield(Base, Symbol("\u2218"))))(t2::AffineTransform, ts::TransformSeries) = compose(t2, ts)
(::typeof(getfield(Base, Symbol("\u2218"))))(ts::TransformSeries, t1::AffineTransform) = compose(ts, t1)
