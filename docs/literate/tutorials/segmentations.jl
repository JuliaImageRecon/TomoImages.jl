# # Measure a Tracer in Segmented Organs
#
# An MRI image shows the anatomy of a mouse; a dynamic MPI image, acquired in another scanner, shows
# a tracer passing through its organs. The MPI image alone cannot tell which voxels belong to which
# organ. This tutorial segments the organs on the MRI image, brings the segmentation into the MPI
# scanner and computes the mean concentration in every organ over time.
#
# See also [Segments and Layers](@ref) for how segmentations are stored, [Produce a
# Segmentation](@ref) for other ways to create them, and [Overlay Images from Two Modalities](@ref)
# for transforms between scanners.

using TomoImages, CairoMakie, ImageSegmentation, LinearAlgebra
include(joinpath(pkgdir(TomoImages), "docs", "utils", "figures.jl")) #hide
nothing #hide

# ## Two scanners
#
# Each scanner reconstructs in its own coordinates, so each gets a space. In the MPI scanner the
# mouse lies rotated by 10 degrees about `z` and shifted; a registration computed this relation as a
# transform from positions in the MPI scanner to positions in the MRI scanner:

struct MRIScanner <: AbstractSpace end
struct MPIScanner <: AbstractSpace end
c, s = cosd(10), sind(10)
t = AffineTransform([c -s 0; s c 0; 0 0 1], [2.0, -1.5, 1.0]; source=MPIScanner(), target=MRIScanner());

# ## The MRI image
#
# 64 × 64 × 16 voxels of 0.5 × 0.5 × 1 mm. The anatomy is a function of the position in millimeters
# in the MRI scanner: a body with two kidneys and the liver, each brighter than the body. A weak
# periodic pattern (amplitude 0.03) stands in for noise.

inside(p, center, radii) = sum(abs2, (p .- center) ./ radii) <= 1
organs = (("kidney left", (-7.0, -3.0, 0.0), (3.5, 5.5, 3.5)),
          ("kidney right", (7.0, -3.0, 0.0), (3.5, 5.5, 3.5)),
          ("liver", (0.0, 8.0, 0.0), (9.0, 4.0, 4.0)))
organ_at(p) = findfirst(o -> inside(p, o[2], o[3]), organs)        # an index into organs, or nothing
function mri_value(p)
  inside(p, (0.0, 0.0, 0.0), (14.0, 14.0, 7.5)) || return 0.0
  k = organ_at(p)
  (k === nothing ? 0.3 : (0.8, 0.8, 0.6)[k]) + 0.03 * sin(5p[1] + 3p[2] + 2p[3])
end
mri_grid = GridGeometry((64, 64, 16); spacing=(0.5, 0.5, 1.0), center=(0.0, 0.0, 0.0), space=MRIScanner())
xyz = (x=GridAxis(1), y=GridAxis(2), z=GridAxis(3))
mri = TomoImage([mri_value(index_to_world(mri_grid, Tuple(i))) for i in CartesianIndices(size(mri_grid))],
                mri_grid; dims=xyz)
summary(mri)

# ## Segmenting the organs
#
# Seeded region growing of ImageSegmentation.jl grows a region from every seed into the voxels of
# similar value. It works on the array, so the seeds are voxel indices; [`world_to_index`](@ref)
# finds the voxel at the center of every organ. Two more seeds mark the rest of the body and the
# space around it:

seed(p, label) = (CartesianIndex(Tuple(round.(Int, world_to_index(mri_grid, p)))), label)
seeds = [[seed(o[2], k) for (k, o) in enumerate(organs)];
         seed((0.0, -10.0, 0.0), 4); seed((-15.0, -15.0, -7.0), 5)]
regions = labels_map(seeded_region_growing(parent(mri), seeds))
nothing #hide

# The labels 1 to 3 are the organs. The body and the space around it are not segments, so their
# labels become 0. The labels on the MRI grid with names make the segmentation:

labels = TomoImage(UInt8.(ifelse.(regions .> 3, 0, regions)), mri_grid; dims=xyz)
seg = Segmentation(labels, [o[1] for o in organs])
segments(seg)

# The volume of every organ is its number of voxels times the volume of a voxel. The organs are
# ellipsoids of 4/3 π · 3.5 · 5.5 · 3.5 ≈ 282 mm³ (kidneys) and 4/3 π · 9 · 4 · 4 ≈ 603 mm³ (liver).
# The voxel counts come close:

volume(s, name) = count(parent(segment(s, name))) * prod(spacing(geometry(s)))
[o[1] => volume(seg, o[1]) for o in organs]

# A slice keeps the segments; here the MRI slice through the kidneys with the outlines of the
# segments:

k = 9 #hide
fig = Figure(size=(420, 380)) #hide
lim = ((-16, 16), (-16, 16)) #hide
ax = world_axis(fig, (1, 1); title="MRI, z = $(index_to_world(mri_grid, (1, 1, k))[3]) mm", limits=lim) #hide
world_image!(ax, mri[z=k]; colorrange=(0, 1)) #hide
for (o, color) in zip(organs, (:deepskyblue, :limegreen, :magenta)) #hide
  mask_outline!(ax, segment(seg[z=k], o[1]); color, linewidth=2) #hide
end #hide
save("segmentations_mri.png", fig) #hide
nothing #hide
# ![A slice of the MRI image with the outlines of the segmented organs](segmentations_mri.png)

# ## The MPI image
#
# 16 × 16 × 4 voxels of 2 × 2 × 4 mm in the MPI scanner, and 30 frames, 0.1 s apart. The tracer
# reaches the liver first and the kidneys later. The concentration at a position in the MPI scanner
# is that of the organ at the same place in the MRI scanner, `t(p)`:

mpi_grid = GridGeometry((16, 16, 4); spacing=(2.0, 2.0, 4.0), center=(0.0, 0.0, 0.0), space=MPIScanner())
times = NumericAxis(0.1 .* (0:29); unit="s")
uptake(time, t0, a) = time > t0 ? a * (time - t0) * exp(-(time - t0) / 0.6) : 0.0
function concentration(p, time)
  k = organ_at(t(p))
  k === nothing ? 0.0 : uptake(time, (0.8, 0.8, 0.3)[k], (1.0, 1.0, 0.6)[k])
end
data = [concentration(index_to_world(mpi_grid, (i, j, l)), time) for i in 1:16, j in 1:16, l in 1:4, time in times]
mpi = TomoImage(data, mpi_grid; dims=(xyz..., time=times))
summary(mpi)

# ## The segmentation in the MPI scanner
#
# The segmentation lies in the MRI scanner, the MPI image in the MPI scanner. [`resample`](@ref)
# brings the segmentation onto the MPI grid through the transform: every MPI voxel takes the label
# at its center, and the organs keep their names.

on_mpi = resample(seg, mpi_grid, t)
summary(on_mpi)

# An MPI voxel holds 64 MRI voxels, so the organs are coarse there and their volumes change:

[o[1] => volume(on_mpi, o[1]) for o in organs]

# ## Tracer in the organs over time
#
# The masks of the organs select voxels of every MPI frame, since they lie on the same grid. The
# mean concentration in an organ, frame by frame:

mean_over(img, mask) = [sum(parent(img[time=k])[mask]) / count(mask) for k in 1:length(times)]
curves = [o[1] => mean_over(mpi, parent(segment(on_mpi, o[1]))) for o in organs]
[name => round(maximum(c); digits=3) for (name, c) in curves]

# The simulated peaks are 0.22 for the kidneys and 0.13 for the liver; the means stay slightly below.
# The figure shows why: some MPI voxels inside the outlines hold no tracer. Each MPI voxel takes the
# label of the MRI voxel nearest to its center. At the edge of an organ, that MRI voxel can lie
# inside the organ while the MPI voxel center lies outside. There the simulation puts no tracer.
#
# In measured data the edges add a second error. The tracer is blurred over neighboring voxels, so a
# voxel at the edge of an organ also holds tracer from outside it.
#
# Left: the frame at 1.1 s, colors from 0 to 0.25, with the outlines of the segments in the colors
# of the curves. Right: the mean concentration per organ; the gray line marks 1.1 s.

fig = Figure(size=(860, 360)) #hide
f = 12 #hide
ax = world_axis(fig, (1, 1); title="MPI, z = -2 mm, t = $(times[f]) s", limits=((-17, 17), (-17, 17))) #hide
world_image!(ax, mpi[z=2, time=f]; colormap=:inferno, colorrange=(0, 0.25)) #hide
for (o, color) in zip(organs, (:deepskyblue, :limegreen, :magenta)) #hide
  mask_edges!(ax, segment(on_mpi[z=2], o[1]); color, linewidth=2) #hide
end #hide
ax2 = Axis(fig[1, 2]; xlabel="time (s)", ylabel="mean concentration") #hide
for ((name, c), color) in zip(curves, (:deepskyblue, :limegreen, :magenta)) #hide
  lines!(ax2, collect(times), c; color, label=name) #hide
end #hide
vlines!(ax2, [times[f]]; color=:gray50) #hide
axislegend(ax2; position=:rt) #hide
save("segmentations_curves.png", fig) #hide
nothing #hide
# ![A frame of the MPI image with the outlines of the organs, and the mean concentration in every organ over time](segmentations_curves.png)
