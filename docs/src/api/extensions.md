# ImageGeoms and ImagePhantoms

With [ImageGeoms.jl](https://github.com/JuliaImageRecon/ImageGeoms.jl) or
[ImagePhantoms.jl](https://github.com/JuliaImageRecon/ImagePhantoms.jl) loaded, package extensions
convert between `ImageGeom` and [`GridGeometry`](@ref) and fill grid geometries with phantoms.

## ImageGeoms.jl

```@docs
GridGeometry(::ImageGeoms.ImageGeom)
ImageGeoms.ImageGeom(::GridGeometry)
TomoImages.support_mask
```

## ImagePhantoms.jl

```@docs
ImagePhantoms.phantom(::GridGeometry, ::Array{<:ImagePhantoms.Object})
```
