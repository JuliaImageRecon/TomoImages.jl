# Images

An image is an array whose grid dimensions lie on a grid geometry, with a named description of
every dimension.

```@docs
AbstractTomoImage
TomoImage
geometry
TomoImages.dims
TomoImages.griddims
meta
selectvalue
Base.similar(::AbstractTomoImage, ::Type, ::GridGeometry)
```

## Axes

Every dimension of an image is a grid axis or is described by a vector of values.

```@docs
GridAxis
NumericAxis
CategoricalAxis
TomoImages.unit
TomoImages.indexof
```

## Image operations

An operation gives an image when every value of the result keeps a known position. The result
then has the dimensions and the metadata of the input.

| Operation | Result |
| --- | --- |
| broadcasting, `map`, arithmetic, `float`, `real`, `conj`, `convert`, `zero`, `copy`, `similar(img)` | image on the same grid |
| `cumsum`, `cumprod`, `accumulate` | image on the same grid |
| indexing and `view` with integers, ranges and colons; `selectdim`, `eachslice`, `dropdims` | image on the selected part of the grid |
| `permutedims`, `reverse`, `rotl90`, `rotr90`, `rot180` | image whose voxels keep their positions |
| `sum`, `prod`, `maximum`, `minimum`, `extrema`, `any`, `all`, `mean` with `dims` | image; a reduced non-grid dimension keeps size 1 with the index `1:1`, a reduced grid dimension becomes one voxel at the center of the grid, as large as the grid along that axis |
| `similar(img, T, grid)` | uninitialized image on `grid` |
| indexing with vectors or masks, `reshape`, `vec`, `repeat`, `cat`, `stack`, `circshift`, `sort`, `diff`, `similar(img, T, dims)` | plain array, as for `parent(img)` |
| `reverse!`, `sort!`, `circshift!` | `ArgumentError`: they would move values while the geometry stays |

`parent(img)` is the array itself, on its device, for any operation outside this table.
