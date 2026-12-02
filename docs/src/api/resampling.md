# Resampling

[`resample`](@ref) puts an image onto another grid, in the same space or through a transform. The
resampler is its first argument.

```@docs
resample
NearestResampler
LinearResampler
BSplineResampler
Tomograms.default_resampler
```

## Implementing a resampler

A resampler is a type of its own with a method of `Tomograms.resample!`; [Write a Resampler](@ref)
shows one.

```@docs
AbstractResampler
Tomograms.resample!
Tomograms.supports
Tomograms.resample_eltype
Tomograms.IndexMap
Tomograms.index_map
```
