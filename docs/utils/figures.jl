# Figures of the documentation (CairoMakie): 2D images drawn in the coordinates of their space,
# every pixel as the quadrilateral it covers, so that rotated grids appear rotated. Included
# invisibly by the pages.

using CairoMakie, TomoImages

# the four corners of pixel (i, j) in the space of g, as the world coordinates `coords` (two of them)
pixel_corners(g, i, j, coords) = [Point2f(index_to_world(g, (i + a, j + b))[collect(coords)])
                                  for (a, b) in ((-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5))]

# a 2D image (or a slice of a 3D image) in the world coordinates `coords`
function world_image!(ax, img; coords=(1, 2), colormap=:grays, colorrange=extrema(parent(img)), kwargs...)
  g = geometry(img)
  D = TomoImages.direction(g)
  # the index axes along the two drawn axes of the space (also a slice of a volume): a heatmap
  if D[collect(coords), :] == [1 0; 0 1]
    xs = [index_to_world(g, (i, 1))[coords[1]] for i in 1:size(g, 1)]
    ys = [index_to_world(g, (1, j))[coords[2]] for j in 1:size(g, 2)]
    return heatmap!(ax, xs, ys, parent(img); colormap, colorrange, kwargs...)
  end
  quads = [pixel_corners(g, i, j, coords) for i in 1:size(g, 1), j in 1:size(g, 2)]
  poly!(ax, vec(quads); color=vec(Float32.(parent(img))), colormap, colorrange, strokewidth=0, kwargs...)
end

# the outline of a 2D grid: the outer edges of its pixels
function outline!(ax, g; kwargs...)
  n1, n2 = size(g)
  corners = [index_to_world(g, c) for c in ((0.5, 0.5), (n1 + 0.5, 0.5), (n1 + 0.5, n2 + 0.5), (0.5, n2 + 0.5), (0.5, 0.5))]
  lines!(ax, Point2f.(corners); kwargs...)
end

function world_axis(fig, pos; title="", limits=nothing, xlabel="x (mm)", ylabel="y (mm)")
  ax = Axis(fig[pos...]; aspect=DataAspect(), title, xlabel, ylabel, xgridvisible=false, ygridvisible=false)
  limits === nothing || limits!(ax, limits...)
  ax
end

# the four corners of the region of voxel (i, j) of a 2D grid: its center ± half the voxel size
function voxel_corners(g, i, j)
  c, D, v = index_to_world(g, (i, j)), TomoImages.direction(g), voxelsize(g)
  [Point2f(c + D * (v .* [a, b])) for (a, b) in ((-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5))]
end

# a grid with its voxel regions, pixel centers, origin and direction arrows, and the voxel size of one
# pixel
function grid_figure(g)
  fig = Figure(size=(560, 460))
  ax = world_axis(fig, (1, 1); title="grid in its space")
  ax.xautolimitmargin = (0.12, 0.05)   # room for the labels at the edges
  ax.yautolimitmargin = (0.05, 0.12)
  n1, n2 = size(g)
  poly!(ax, vec([voxel_corners(g, i, j) for i in 1:n1, j in 1:n2]); color=:transparent, strokecolor=:gray80,
        strokewidth=1)
  poly!(ax, voxel_corners(g, n1, n2); color=(:mediumpurple, 0.25), strokecolor=:mediumpurple, strokewidth=1)
  v = voxelsize(g)
  text!(ax, Point2f(index_to_world(g, (n1, n2 + 0.5))); text="voxel size $(v[1]) × $(v[2])", color=:mediumpurple,
        fontsize=13, align=(:center, :bottom), offset=(0, 12))
  centers = [Point2f(index_to_world(g, (i, j))) for i in 1:n1, j in 1:n2]
  scatter!(ax, vec(centers); color=:gray50, markersize=5)
  o = Point2f(TomoImages.origin(g))
  scatter!(ax, [o]; color=:darkorange, markersize=12)
  text!(ax, o; text="origin: center of pixel (1, 1)", offset=(8, -16), color=:darkorange, fontsize=13)
  for (d, c) in ((1, :steelblue), (2, :seagreen))
    v = Point2f(TomoImages.direction(g)[:, d] * spacing(g)[d] * 2)
    arrows2d!(ax, [o], [v]; color=c)
    text!(ax, o + v; text="index axis $d", color=c, fontsize=13, offset=d == 1 ? (6, -18) : (-70, 6))
  end
  fig
end

# the outline of a mask on an axis-aligned 2D grid, in world coordinates
mask_outline!(ax, mask; kwargs...) = contour!(ax, axiscoords(geometry(mask), 1), axiscoords(geometry(mask), 2),
                                              Float32.(parent(mask)); levels=[0.5], kwargs...)

# the outline of a mask on a 2D grid along the edges of its pixels (for coarse grids, where a contour
# through the pixel centers looks smaller than the pixels), in the world coordinates `coords`
function mask_edges!(ax, mask; coords=(1, 2), kwargs...)
  g, m = geometry(mask), parent(mask)
  n1, n2 = size(m)
  inmask(i, j) = 1 <= i <= n1 && 1 <= j <= n2 && m[i, j]
  w(i, j) = Point2f(index_to_world(g, (i, j))[collect(coords)])
  pts = Point2f[]
  for i in 0:n1, j in 1:n2   # edges between pixel (i, j) and (i + 1, j)
    inmask(i, j) != inmask(i + 1, j) && append!(pts, [w(i + 0.5, j - 0.5), w(i + 0.5, j + 0.5)])
  end
  for i in 1:n1, j in 0:n2   # edges between pixel (i, j) and (i, j + 1)
    inmask(i, j) != inmask(i, j + 1) && append!(pts, [w(i - 0.5, j + 0.5), w(i + 0.5, j + 0.5)])
  end
  linesegments!(ax, pts; kwargs...)
end
