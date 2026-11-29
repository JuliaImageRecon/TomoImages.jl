"""
    IndexMap{N,T}

The affine map from a voxel index `j` of the output grid to the continuous voxel index `i = M * j +
c` of the input grid at the same position (after the transform, if any). `isbits`, so that kernels
take it as an argument; `m(j)` evaluates it.
"""
struct IndexMap{N,T,L}
  M::SMatrix{N,N,T,L}
  c::SVector{N,T}
end

@inline (m::IndexMap{N,T})(j) where {N,T} = m.M * SVector{N,T}(Tuple(j)) + m.c

"""
    index_map(out, in[, t]; eltype)

The [`IndexMap`](@ref) from the voxels of the geometry `out` to the continuous voxel indices of the
geometry `in`: the position of output voxel `j` in the space of `out`, mapped by `t` into the space
of `in` (without `t`, positions are taken as they are), as an index of `in`; along an axis of `in`
with spacing 0 (one voxel) the index is 1. Both geometries need the same numbers of index and world
dimensions. The map is computed in `Float64` and stored in `eltype`, by default the promotion of the
element types of `out`, `in` and `t` ([`resample`](@ref) passes one derived from the data instead).
It does not check spaces; [`resample`](@ref) does before it calls `index_map`.
"""
function index_map(out::GridGeometry{N,W}, in::GridGeometry{N,W}, t=nothing;
                   eltype::Type{T}=map_default_eltype(out, in, t)) where {N,W,T}
  A, b = transform_parts(t, W)
  So = Diagonal(SVector{N,Float64}(spacing(out)))
  # along an input axis with spacing 0 (one voxel) every position has the index 1
  Si = Diagonal(map(s -> iszero(s) ? 0.0 : 1 / s, SVector{N,Float64}(spacing(in))))
  Do = SMatrix{W,N,Float64}(direction(out))
  Di = SMatrix{W,N,Float64}(direction(in))
  oo = SVector{W,Float64}(origin(out))
  oi = SVector{W,Float64}(origin(in))
  # i = Si Di' (A (oo + Do So (j - 1)) + b - oi) + 1
  M = Si * Di' * A * Do * So
  c = Si * (Di' * (A * (oo - Do * So * ones(SVector{N,Float64})) + b - oi)) .+ 1
  IndexMap{N,T,N * N}(SMatrix{N,N,T}(M), SVector{N,T}(c))
end

map_default_eltype(out, in, ::Nothing) = promote_type(Base.eltype(out), Base.eltype(in))
map_default_eltype(out, in, ::AffineTransform{W,T}) where {W,T} = promote_type(Base.eltype(out), Base.eltype(in), T)

transform_parts(::Nothing, W) = SMatrix{W,W,Float64}(I), zeros(SVector{W,Float64})
transform_parts(t::AffineTransform{W}, ::Integer) where {W} = SMatrix{W,W,Float64}(t.A), SVector{W,Float64}(t.b)
