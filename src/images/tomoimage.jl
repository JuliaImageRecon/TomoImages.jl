"""
    AbstractTomogram{T,N}

Supertype of arrays that know where their voxels are. An image implements the `AbstractArray`
interface and the accessors `parent`, [`geometry`](@ref), [`Tomograms.dims`](@ref) and
[`meta`](@ref); functions of this package use only these, never the fields of an image type.
"""
abstract type AbstractTomogram{T,N} <: AbstractArray{T,N} end

"""
    Tomogram(data, geom; dims=(x1=GridAxis(1), ..., dim_d=Base.OneTo(n), ...), meta=(;))

A tomographic image: an array `data` whose grid dimensions lie on the geometry `geom`, with a named
description of every dimension.

* `dims`: a `NamedTuple` with one entry per dimension of `data`, in order. A [`GridAxis`](@ref)`(k)`
  marks index axis `k` of the geometry; every grid axis appears once. Any other dimension is
  described by a vector with one value per index: a [`NumericAxis`](@ref) (ordered coordinates with
  a unit), a [`CategoricalAxis`](@ref) (labels), or any `AbstractVector`. The names are part of the
  type. Default: the grid axes `x1, x2, ...` first, then `dim_d = Base.OneTo(n)` for further
  dimensions. An entry `nothing` is replaced by `Base.OneTo(n)`.
* `meta`: stored and returned by [`meta`](@ref); this package does not read it.

Operations that keep every voxel at its position give a `Tomogram` with the dimensions and the
metadata of `img`:

* indexing and `view` with integers, ranges and colons, also by name (`img[time=3]`), as long as a
  grid dimension is left; the geometry is the selected part of the grid;
* `reverse`, with a geometry whose direction is flipped;
* `permutedims`, `map` and broadcasting, with the same geometry. A broadcast whose result has
  another size than the image gives a plain array.

Other indices, such as vectors and logical masks, give a plain array. `map` and broadcasting with
several images need them in one space and on the same grid; `map` also needs all arguments of the
same size. `parent(img)` is the array, on whatever device it lives.

Throws an `ArgumentError` or a `DimensionMismatch` if `dims` does not fit the data and the geometry.

# Example
```julia
g = GridGeometry((40, 40, 20); spacing=(1.0, 1.0, 2.0))
img = Tomogram(rand(Float32, 2, 40, 40, 20, 100), g;
                   dims=(contrast=CategoricalAxis(["tracer A", "tracer B"]),
                         x=GridAxis(1), y=GridAxis(2), z=GridAxis(3),
                         time=NumericAxis(range(0, step=0.02, length=100); unit="s")))
img[contrast=2, time=51]                    # by index: a 40x40x20 Tomogram on g
selectvalue(img; contrast="tracer B", time=1.0)   # the same, by value
```
"""
struct Tomogram{T,N,A<:AbstractArray{T,N},G<:AbstractGeometry,D<:NamedTuple,M} <: AbstractTomogram{T,N}
  data::A
  geom::G
  dims::D
  meta::M
end

function Tomogram(data::AbstractArray, geom::AbstractGeometry;
                   dims::NamedTuple=default_dims(Val(ndims(geom)), ndims(data)),
                      meta=NamedTuple())
  N, Ns = ndims(data), ndims(geom)
  length(dims) == N || throw(ArgumentError("dims needs one entry per dimension of the data ($N), got $(length(dims))"))
  # fill the default index vectors of non-grid dimensions
  dims = NamedTuple{keys(dims)}(map((a, n) -> a === nothing ? Base.OneTo(n) : a, Tuple(dims), size(data)))
  grid = [d for d in 1:N if dims[d] isa GridAxis]
  sort([dims[d].index for d in grid]) == 1:Ns ||
    throw(ArgumentError("every index axis 1 to $Ns of the geometry needs exactly one GridAxis in dims, got " *
                        "$(Tuple(dims[d].index for d in grid))"))
  for d in 1:N
    name, a = keys(dims)[d], dims[d]
    if a isa GridAxis
      size(data, d) == size(geom, a.index) ||
        throw(DimensionMismatch("dimension $d ($name) of the data has size $(size(data, d)), index axis " *
                                "$(a.index) of the geometry $(size(geom, a.index))"))
    elseif a isa AbstractVector
      length(a) == size(data, d) ||
        throw(DimensionMismatch("axis $name has length $(length(a)), dimension $d of the data $(size(data, d))"))
    else
      throw(ArgumentError("axis $name must be a GridAxis or an AbstractVector, got $(typeof(a))"))
    end
  end
  Tomogram(data, geom, dims, meta)
end

Base.parent(img::Tomogram) = img.data

"""
    geometry(img)

The geometry of the grid dimensions of `img`.
"""
geometry(img::Tomogram) = img.geom

"""
    dims(img)

The description of every dimension of `img`, in order, as a `NamedTuple`: a [`GridAxis`](@ref) for
the grid dimensions and a vector of values for the others. Public, not exported: DimensionalData.jl
exports a function of the same name.
"""
dims(img::Tomogram) = img.dims

"""
    meta(img)

The metadata of `img`.
"""
meta(img::Tomogram) = img.meta

"""
    griddims(img)

The array dimensions of the index axes `1, 2, ...` of the geometry of `img`: `griddims(img)[k]`
is the dimension marked `GridAxis(k)`.
"""
griddims(img::AbstractTomogram) = ntuple(k -> griddim(Tuple(dims(img)), k), Val(ndims(geometry(img))))

function griddim(D::Tuple, k)
  for d in eachindex(D)
    a = D[d]
    a isa GridAxis && a.index == k && return d
  end
  throw(ArgumentError("no dimension is index axis $k of the geometry"))
end

space(img::AbstractTomogram) = space(geometry(img))

# the same image description around other data of the same shape
rewrap(img::Tomogram, data) = Tomogram(data, img.geom, img.dims, img.meta)

Base.size(img::Tomogram) = size(img.data)
Base.IndexStyle(::Type{<:Tomogram{T,N,A}}) where {T,N,A} = IndexStyle(A)
Base.@propagate_inbounds Base.getindex(img::Tomogram{T,N}, I::Vararg{Int,N}) where {T,N} = img.data[I...]
Base.@propagate_inbounds Base.getindex(img::Tomogram, i::Int) = img.data[i]
Base.@propagate_inbounds Base.setindex!(img::Tomogram{T,N}, v, I::Vararg{Int,N}) where {T,N} =
  (img.data[I...] = v; img)
Base.@propagate_inbounds Base.setindex!(img::Tomogram, v, i::Int) = (img.data[i] = v; img)

# Without a size, similar has the axes of img: the same voxels on the same grid. With a size, the
# positions of the voxels are unknown (a permutation, a reduction, a concatenation), so the result
# is an array like the data, on its device, for the generic functions of Base and other packages.
Base.similar(img::Tomogram, ::Type{S}) where {S} = rewrap(img, similar(img.data, S))
Base.similar(img::Tomogram, ::Type{S}, dims::Dims) where {S} = similar(img.data, S, dims)

"""
    similar(img, T, grid::GridGeometry)

An uninitialized [`Tomogram`](@ref) with element type `T` on `grid`, with the dimensions and the
metadata of `img`: its grid dimensions have the size of `grid`, its other dimensions that of `img`.
The data is an array like the data of `img`, on the same device. `grid` needs as many index
dimensions as the geometry of `img`; throws an `ArgumentError` otherwise.

`similar(img)` and `similar(img, T)` give an image on the grid of `img`. `similar(img, T, dims)`
with a size gives an array like the data of `img`, since the size alone does not place the voxels.
"""
function Base.similar(img::AbstractTomogram, ::Type{S}, grid::GridGeometry) where {S}
  ndims(grid) == ndims(geometry(img)) ||
    throw(ArgumentError("the grid has $(ndims(grid)) index dimensions, the geometry of the image $(ndims(geometry(img)))"))
  data = parent(img)
  sd = griddims(img)
  outsize = ntuple(d -> (k = findfirst(==(d), sd); k === nothing ? size(data, d) : size(grid, k)), ndims(data))
  Tomogram(similar(data, S, outsize), grid, dims(img), meta(img))
end
Base.copy(img::Tomogram) = rewrap(img, copy(img.data))

# map is elementwise, so every value stays at its voxel; with several arguments it is broadcasting
# without the expansion of dimensions
Base.map(f, img::Tomogram) = rewrap(img, map(f, img.data))
function Base.map(f, img::Tomogram, rest::AbstractArray...)
  all(a -> size(a) == size(img), rest) ||
    throw(DimensionMismatch("map needs arguments of the same size, got $(size(img)) and $(map(size, rest))"))
  f.(img, rest...)
end
# resolves the ambiguity with the method of StaticArrays for a static second argument
Base.map(f, img::Tomogram, a::StaticArray, rest::AbstractArray...) = invoke(map, Tuple{Any,Tomogram,Vararg{AbstractArray}}, f, img, a, rest...)

Adapt.adapt_structure(to, img::Tomogram) = rewrap(img, adapt(to, img.data))

function Base.summary(io::IO, img::Tomogram)
  print(io, Base.dims2string(size(img)), " Tomogram{", eltype(img), "} in ", spacename(space(img)),
        " with dims ", join(keys(img.dims), ", "))
end
