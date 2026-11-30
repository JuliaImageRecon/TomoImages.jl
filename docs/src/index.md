# TomoImages.jl

*Placement, orientation and dimensions for tomographic images.*

TomoImages.jl stores a reconstructed image together with its place in space. It records where
each voxel lies and how the grid is oriented. It records the coordinate system of these positions,
called a *space*. It also records what each dimension means. With this information, images from
different scanners and modalities can be compared and resampled onto each other, on the CPU or a
GPU.

```@example home
using TomoImages

# 64 × 64 × 32 voxels of 0.5 × 0.5 × 1 mm in LPS, the patient space with +x toward the patient's
# left, +y toward the back and +z toward the head; origin: the center of the first voxel
g = GridGeometry((64, 64, 32); spacing=(0.5, 0.5, 1.0), origin=(-15.75, -15.75, -15.5), space=LPS())
# the three array dimensions are the index axes 1 to 3 of the grid, named x, y and z
img = TomoImage(rand(Float32, 64, 64, 32), g; dims=(x=GridAxis(1), y=GridAxis(2), z=GridAxis(3)))
slice = img[z=16]                               # a 64 × 64 image that keeps its place in the volume
index_to_world(geometry(slice), (1, 1)), space(slice)
```

```@example home
coarse = GridGeometry((32, 32, 16); spacing=(1.0, 1.0, 2.0), origin=(-15.5, -15.5, -15.0), space=LPS())
summary(resample(img, coarse))                  # the image on a coarser grid, multilinear interpolation
```

!!! warning
    TomoImages.jl is in an early stage of development; its interface may change between versions.

## Background

A tomographic image shows the inside of an object, slice by slice or as a volume, without cutting it
open (*tomos*: slice). It is not recorded directly but computed from measurements taken outside the
object: computed tomography (CT) reconstructs it from X-ray projections, magnetic resonance imaging
(MRI) from the signal of nuclear spins in k-space, magnetic particle imaging (MPI) from the response
of magnetic nanoparticles injected as a tracer, emission tomography (PET, SPECT) from the decays of
a radioactive tracer. Each reconstruction ends with an array, and an array knows only indices.

An array does not record how far apart its voxels are. It does not record whether the volume was
tilted against the scanner, or whether its positions are scanner or patient coordinates. It does not
record which dimensions are space and which are time, contrast, coil or echo. (In MPI, contrast
means one image per tracer.) Two images whose numbers look alike may cover different parts of the
body.

Registration, segmentation and viewers need this information. So does overlaying an MPI image on a
CT image. It must stay correct through every slice, permutation and resampling. TomoImages keeps it
with the image, as Rasters.jl does for the coordinate systems of maps (see
[Related Packages](@ref)). The package never converts lengths: all geometries that meet use the
same unit. The examples use millimeters, as DICOM and NIfTI do.

## Scope

**Grid geometries.** A grid has an origin (the center of the first voxel), a spacing, a voxel size
and a direction matrix for rotated and reflected grids. It lies in a space. Grids have any number of
dimensions, and a slice keeps its place in the space of its volume.

**Spaces as types.** TomoImages has a default space and the patient spaces LPS and RAS. Other
packages define their own, for example for the coordinates of a scanner. Images in different spaces
are only combined through a transform that connects the spaces.

**Images with named dimensions.** A `TomoImage` wraps any `AbstractArray`, also a GPU array. It adds
the geometry, a name for every dimension, values or labels for the other dimensions (time,
contrast, coil, echo), and metadata. Grid dimensions may sit anywhere among the others, as in MPI
reconstructions with (contrast, x, y, z, time). Operations that keep the voxels in place, such as
indexing with ranges, `permutedims`, broadcasting and reductions, give images again.

**Transforms and resampling.** Transforms are checked when they are composed or used. `resample`
puts an image onto another grid; if the spaces differ, it goes through a transform. Nearest-neighbor
and multilinear interpolation run in one KernelAbstractions kernel on CPUs and GPUs. B-splines use
Interpolations.jl and run on the CPU. Other packages can add their own resamplers. Integer images
such as label maps are resampled with the nearest neighbor by default, so labels are not averaged.

**Segmentations.** A `Segmentation` holds named segments, such as organs, on a grid. Overlapping
segments lie in layers.

**Extension by other packages.** The package depends on Adapt, Interpolations, KernelAbstractions,
LinearAlgebra and StaticArrays. Other packages add spaces, resamplers and image types by
subtyping.

**Not in scope.** Reconstruction, registration, segmentation, reading scanner files and displaying
images are tasks of other packages, which exchange their results through these types.

## Where to go next

- [Getting Started](@ref) builds a grid and an image, selects parts of it and resamples it onto a
  rotated grid.
- Tutorials:
  - [Explore a Tomographic Image](@ref): slices, positions and measurements in millimeters.
  - [Overlay Images from Two Modalities](@ref): two scanners connected by a transform.
  - [Analyze a Dynamic Image](@ref): frames over time.
  - [Measure a Tracer in Segmented Organs](@ref): segment an MRI image, measure in an MPI image.
- How-to guides: [Wrap a Reconstruction in a TomoImage](@ref), [Define a Space](@ref),
  [Write a Resampler](@ref), [Produce a Segmentation](@ref).
- Explanation: [Grids, Spaces and Transforms](@ref) and [Segments and Layers](@ref).
- Reference: [Spaces and Grids](api/grids.md), [Transforms](api/transforms.md),
  [Images](api/images.md), [Resampling](api/resampling.md), [Segmentations](api/segmentations.md),
  [ImageGeoms and ImagePhantoms](api/extensions.md),
  [Conventions of Formats and Packages](@ref) and [Related Packages](@ref).
