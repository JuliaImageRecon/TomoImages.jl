# Grid geometries. Spacings, origins and directions are dyadic (sums of powers of two) or 90-degree
# rotations, so positions are exact and compared with ==.

@testitem "Spaces" tags = [:spaces] begin
  struct Session <: AbstractSpace
    id::Int
  end
  # a space is a value: equal when it is the same coordinate system
  @test LPS() == LPS()
  @test LPS() != RAS()
  @test Session(1) == Session(1)
  @test Session(1) != Session(2)
  @test TomoImages.spacename(LPS()) == "LPS"
  @test TomoImages.spacename(Session(3)) == "Session"
  @test isbitstype(Session)
end

@testitem "GridGeometry: positions" tags = [:geometry] begin
  using StaticArrays
  g = GridGeometry((4, 3, 2); spacing=(0.5, 2.0, 1.0), origin=(1.0, -2.0, 0.25), space=LPS())
  # the origin is the center of the first voxel
  @test index_to_world(g, (1, 1, 1)) == SVector(1.0, -2.0, 0.25)
  # x = origin + direction * (spacing .* (i .- 1)), with the identity direction
  @test index_to_world(g, (3, 2, 2)) == SVector(2.0, 0.0, 1.25)
  # world_to_index inverts index_to_world, also for fractional indices
  for i in ((1, 1, 1), (4, 3, 2), (2.5, 1.5, 1.75))
    @test world_to_index(g, index_to_world(g, i)) == SVector(i)
  end
  # the affine matrix in homogeneous coordinates gives the same positions
  @test affine(g) * SVector(3, 2, 2, 1) == SVector(2.0, 0.0, 1.25, 1.0)
  # fov spans from edge to edge, the center lies midway between the outermost voxel centers
  @test fov(g) == SVector(2.0, 6.0, 2.0)
  @test fov_center(g) == (index_to_world(g, (1, 1, 1)) + index_to_world(g, (4, 3, 2))) / 2
  @test axiscoords(g, 2) == [-2.0, 0.0, 2.0]
  @test isbits(g)
  # center instead of origin, also for a rotated grid
  c = GridGeometry((4, 3, 2); spacing=(0.5, 2.0, 1.0), center=(1.0, 2.0, 3.0))
  @test fov_center(c) ≈ [1.0, 2.0, 3.0]
  @test index_to_world(c, (1, 1, 1)) ≈ [0.25, 0.0, 2.5]
  r = GridGeometry((5, 4); spacing=(1.0, 2.0), center=(1.0, -1.0), direction=[0.0 -1.0; 1.0 0.0])
  @test fov_center(r) ≈ [1.0, -1.0]
  @test_throws ArgumentError GridGeometry((4, 3); origin=(0.0, 0.0), center=(0.0, 0.0))
  @inferred GridGeometry((4, 3, 2); center=(0, 0, 0))
end

@testitem "GridGeometry: element type" tags = [:geometry] begin
  # derived from the floating-point arguments given; integers and defaults do not count
  @test eltype(GridGeometry((4, 4))) == Float64
  @test eltype(GridGeometry((4, 4); center=(0, 0), direction=[0 -1; 1 0])) == Float64
  @test eltype(GridGeometry((4, 4); spacing=(0.5f0, 0.5f0), center=(0, 0))) == Float32
  @test eltype(GridGeometry((4, 4); origin=(1.0f0, 2.0f0))) == Float32
  @test eltype(GridGeometry((4, 4); spacing=(1, 0.5f0))) == Float32
  @test eltype(GridGeometry((4, 4); direction=Float32[0 -1; 1 0])) == Float32
  # mixed floating-point types promote
  @test eltype(GridGeometry((4, 4); spacing=(0.5f0, 0.5f0), origin=(1.0, 2.0))) == Float64
  # the keyword overrides
  g = GridGeometry((4, 4); spacing=(0.5, 0.5), center=(1.0, 2.0), eltype=Float32)
  @test eltype(g) == Float32
  @test fov_center(g) ≈ [1, 2]
  @test eltype(GridGeometry((4, 4); eltype=Float16)) == Float16
  @test_throws ArgumentError GridGeometry((4, 4); eltype=Int)
  @test_throws ArgumentError GridGeometry((4, 4); spacing=(1.0, 1.0, 1.0))
  @inferred GridGeometry((4, 3, 2); spacing=(0.5f0, 1.0f0, 2.0f0), center=(0, 0, 0))
  # a type given as a keyword is inferred where it is a constant, as in a calling function
  grid32() = GridGeometry((4, 3, 2); eltype=Float32)
  @inferred grid32()
end

# Every function of a grid answers in the element type of the grid. The loop runs over the types the
# way other tests run over array types; what depends on the type is written in terms of T (the
# tolerance), so one set of assertions serves all types.
@testitem "GridGeometry: functions keep the element type" tags = [:geometry] begin
  for T in (Float16, Float32, Float64)
    @testset "$T" begin
      g = GridGeometry((8, 6, 4); spacing=T.((0.5, 1.0, 2.0)), center=(1, -2, 3), space=LPS())
      ref = GridGeometry((8, 6, 4); spacing=(0.5, 1.0, 2.0), center=(1, -2, 3), space=LPS())
      @test eltype(g) == T && eltype(voxelsize(g)) == T
      @test eltype(index_to_world(g, (2, 3, 1))) == T
      @test eltype(world_to_index(g, (0, 0, 0))) == T
      @test eltype(fov(g)) == T && eltype(fov_center(g)) == T
      @test eltype(axiscoords(g, 2)) == T
      @test eltype(affine(g)) == T
      @test eltype(g[2:2:8, :, 3]) == T && eltype(g[1, 2, 3]) == T
      @test eltype(TomoImages.subgrid(g, (2:4, 1:6, 1:4))) == T
      # the positions are those of the Float64 grid, to the precision of T
      @test index_to_world(g, (8, 6, 4)) ≈ index_to_world(ref, (8, 6, 4)) rtol = 4eps(T)
      @test fov_center(g) ≈ [1, -2, 3] rtol = 4eps(T)
      # a slice with spacing 0 and grids with another voxel size
      s = GridGeometry((8, 6, 1); spacing=T.((0.5, 1.0, 0.0)), voxelsize=T.((0.5, 1.0, 2.0)))
      @test eltype(world_to_index(s, (0, 0, 3))) == T && all(isfinite, world_to_index(s, (0, 0, 3)))
      @test eltype(fov(s)) == T
    end
  end
end

# The voxel size sets the outer boundary of a grid (fov, in), not the positions of its voxels. On an
# axis with one voxel (a slice) it is the thickness, and it may be 0.
@testitem "GridGeometry: voxel size" tags = [:geometry] begin
  using StaticArrays
  for T in (Float32, Float64)
    @testset "$T" begin
      # by default the voxels are as wide as the spacing
      g = GridGeometry((4, 3, 2); spacing=T.((0.5, 2.0, 1.0)), origin=(1, -2, 0))
      @test voxelsize(g) == spacing(g) && eltype(voxelsize(g)) == T
      @test fov(g) == SVector{3,T}(2, 6, 2)

      # a slice with spacing 0, so the voxel size is 0 too
      s = GridGeometry((4, 3, 1); spacing=T.((0.5, 2.0, 0.0)), origin=(1, -2, 5))
      @test voxelsize(s) == SVector{3,T}(0.5, 2, 0)
      @test index_to_world(s, (2, 3, 1)) == SVector{3,T}(1.5, 2, 5)
      # positions off the plane project onto it: index 1 along the slice axis
      @test world_to_index(s, (1.5, 2, 7)) == SVector{3,T}(2, 3, 1)
      @test all(isfinite, world_to_index(s, (1.5, 2, 7)))
      @test_throws ArgumentError fov(s)
      @test_throws ArgumentError (1, -2, 5) in s
      @test fov_center(s) == SVector{3,T}(1.75, 0, 5)

      # a slice of known thickness, given as spacing or as voxel size
      for t in (GridGeometry((4, 3, 1); spacing=T.((0.5, 2.0, 3.0)), origin=(1, -2, 5)),
                GridGeometry((4, 3, 1); spacing=T.((0.5, 2.0, 0.0)), voxelsize=T.((0.5, 2.0, 3.0)), origin=(1, -2, 5)))
        @test voxelsize(t)[3] == 3 && fov(t)[3] == 3
        @test (1, -2, 6.25) in t && !((1, -2, 6.75) in t) && (1, -2, 3.75) in t
      end

      # overlapping slices: the voxel size extends the boundary, the centers stay
      o = GridGeometry((2, 2, 4); spacing=T.((1, 1, 1)), voxelsize=T.((1, 1, 2)), origin=(0, 0, 0))
      @test index_to_world(o, (1, 1, 4)) == SVector{3,T}(0, 0, 3)
      @test fov(o) == SVector{3,T}(2, 2, 5)
      @test (0, 0, 3.75) in o && !((0, 0, 4.25) in o) && (0, 0, -0.75) in o

      # subgrids keep the voxel size: a step of 2 leaves gaps between the voxels
      @test voxelsize(g[1:2:4, :, :]) == SVector{3,T}(0.5, 2, 1) && spacing(g[1:2:4, :, :]) == SVector{3,T}(1, 2, 1)
      @test voxelsize(g[:, :, 2]) == SVector{2,T}(0.5, 2)
      @test voxelsize(o[:, :, 2:2]) == SVector{3,T}(1, 1, 2)

      # transforms move the voxels, the voxel size stays
      flip = transform_geometry(GridGeometry((4, 3, 1); spacing=T.((0.5, 2.0, 0.0)), space=LPS()),
                                transform_between(LPS(), RAS()))
      @test voxelsize(flip) == SVector{3,T}(0.5, 2, 0)

      # isapprox compares the voxel sizes
      @test isapprox(s, s) && !isapprox(s, GridGeometry((4, 3, 1); spacing=T.((0.5, 2.0, 1.0)), origin=(1, -2, 5)))
      @test !isapprox(o, GridGeometry((2, 2, 4); spacing=T.((1, 1, 1)), origin=(0, 0, 0)))
      @test isapprox(GridGeometry((1,); spacing=(T(0),)), GridGeometry((1,); spacing=(T(0),)))
      # voxel sizes within atol are equal; an explicit atol applies to them too
      a = GridGeometry((2, 2); spacing=T.((1, 1)))
      @test isapprox(a, GridGeometry((2, 2); spacing=T.((1, 1)), voxelsize=(1, 1 + T(1e-4))))
      @test !isapprox(a, GridGeometry((2, 2); spacing=T.((1, 1)), voxelsize=(1, 1 + T(1e-2))); atol=T(1e-3))
      # without any positive length the tolerance still covers rounding of a large origin
      z = GridGeometry((1, 1); spacing=T.((0, 0)), origin=T.((1000, 1000)))
      @test isapprox(z, GridGeometry((1, 1); spacing=T.((0, 0)), origin=(nextfloat(T(1000)), T(1000))))
      # a rotation keeps the voxel size, also in another element type
      Rz = AffineTransform(T[0 -1 0; 1 0 0; 0 0 1], zeros(T, 3); source=LPS(), target=RAS())
      r = transform_geometry(GridGeometry((4, 3, 2); spacing=T.((1, 2, 1)), voxelsize=T.((1, 2, 3)), space=LPS()), Rz;
                             eltype=Float64)
      @test voxelsize(r) == [1, 2, 3] && eltype(r) == Float64
    end
  end

  # 0 only on an axis with one voxel, never negative or not finite
  @test_throws ArgumentError GridGeometry((2, 1); spacing=(0.0, 1.0))
  @test_throws ArgumentError GridGeometry((2, 1); voxelsize=(0.0, 1.0))
  @test_throws ArgumentError GridGeometry((2, 1); voxelsize=(1.0, -1.0))
  @test_throws ArgumentError GridGeometry((2, 1); voxelsize=(1.0, NaN))
  @test_throws ArgumentError GridGeometry((2, 1); voxelsize=(1.0, 1.0, 1.0))
  # the element type follows a floating-point voxel size like any other argument
  @test eltype(GridGeometry((2, 1); voxelsize=(1.0f0, 1.0f0))) == Float32
  @test eltype(GridGeometry((2, 1); spacing=(1.0f0, 1.0f0), voxelsize=(1, 3))) == Float32
  @test eltype(GridGeometry((2, 1); spacing=(1.0f0, 1.0f0), voxelsize=(1.0, 3.0))) == Float64
  # 0 is refused on an axis with several voxels also in 3D, Inf also on an axis with one voxel
  @test_throws ArgumentError GridGeometry((4, 2, 1); spacing=(1.0, 0.0, 0.0))
  @test_throws ArgumentError GridGeometry((2, 1); spacing=(1.0, Inf))
  @test_throws ArgumentError GridGeometry((2, 1); spacing=(-1.0, 1.0))
  # a voxel size of 0 with a positive spacing: fov and in throw, and say what is needed
  q = GridGeometry((2, 1); spacing=(1.0, 1.0), voxelsize=(1.0, 0.0))
  err = try fov(q) catch e; e end
  @test err isa ArgumentError && occursin("positive voxel size", err.msg) && occursin("(1.0, 0.0)", err.msg)
  @test_throws ArgumentError (0.0, 0.0) in q
  # -0.0 is stored as 0.0, so that equal grids compare equal
  @test GridGeometry((2, 1); spacing=(1.0, -0.0)) == GridGeometry((2, 1); spacing=(1.0, 0.0))
  @test spacing(GridGeometry((2, 1); spacing=(1.0, -0.0)))[2] === 0.0
  # show prints the voxel size only where it differs from the spacing
  shown(g) = sprint(show, MIME"text/plain"(), g)
  @test occursin("voxelsize: (1.0, 2.0)", shown(GridGeometry((4, 1); spacing=(1, 0), voxelsize=(1, 2))))
  @test !occursin("voxelsize", shown(GridGeometry((4, 4))))
  # inferred
  @inferred GridGeometry((4, 1); spacing=(1.0, 0.0), voxelsize=(1.0, 2.0))
  @inferred world_to_index(GridGeometry((4, 1); spacing=(1.0, 0.0)), (0.0, 3.0))
  @inferred fov(GridGeometry((4, 2); voxelsize=(1.0, 3.0)))
  @inferred TomoImages.default_atol(GridGeometry((2, 1); spacing=Float16.((1, 0))))
end

# fov and in computed as before where the voxel size is the spacing: fov as spacing * size (one
# rounding), in as 0.5 <= world_to_index <= size + 0.5 in voxel indices.
@testitem "GridGeometry: boundary as before" tags = [:geometry] begin
  g = GridGeometry((4, 3); spacing=(0.1, 0.3), origin=(0.3, -0.2))
  @test fov(g) == [0.1 * 4, 0.3 * 3]
  # at the edges bit for bit the check in voxel indices, one and two ulps around them
  old(x) = all(0.5 .<= world_to_index(g, x) .<= size(g) .+ 0.5)
  for e in (0.25, 0.65), k in -2:2
    x = (e + k * eps(e), 0.0)
    @test (x in g) == old(x)
  end
  # away from the edges in agrees with nearest-neighbor resampling of ones onto a one-voxel grid
  img = TomoImage(ones(4, 3), g)
  inside(x) = parent(resample(NearestResampler(), img, GridGeometry((1, 1); origin=x)))[1] == 1
  for x in ((0.3, 0.0), (0.649, 0.0), (0.651, 0.0), (0.4, 0.549), (0.4, 0.551))
    @test (x in g) == inside(x)
  end
end

# Grids that are rotated or of lower dimension than their space, with spacing 0 or another voxel size
@testitem "GridGeometry: voxel size on rotated grids" tags = [:geometry] begin
  using StaticArrays, LinearAlgebra
  a, b = 0.3, 0.7
  R = SMatrix{3,3}([cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1]) * SMatrix{3,3}([1 0 0; 0 cos(b) -sin(b); 0 sin(b) cos(b)])
  sl = GridGeometry((4, 3, 1); spacing=(1.0, 2.0, 0.0), voxelsize=(1.0, 2.0, 3.0), origin=(1.0, 2.0, 3.0),
                    direction=R)
  c = index_to_world(sl, (2, 3, 1))
  # off the plane along the slice normal: the same index, inside up to half the voxel size
  @test world_to_index(sl, c + 5 * R[:, 3]) ≈ [2, 3, 1]
  @test (c + 1.4 * R[:, 3]) in sl && !((c + 1.6 * R[:, 3]) in sl)
  @test fov(sl) ≈ [4, 6, 3]
  # the index map agrees with world_to_index after index_to_world
  vol = GridGeometry((5, 4, 3); spacing=(1.0, 1.5, 2.0), origin=(-1.0, 0.0, 2.0))
  m = TomoImages.index_map(vol, sl)
  @test all(m(Tuple(j)) ≈ world_to_index(sl, index_to_world(vol, Tuple(j))) for j in CartesianIndices(size(vol)))
  # a 2D grid in a 3D space with spacing 0 on its second axis
  p = GridGeometry((4, 1); spacing=(1.0, 0.0), voxelsize=(1.0, 2.0), origin=(0.0, 0.0, 0.0), direction=R[:, 1:2])
  o = index_to_world(p, (1, 1))
  @test world_to_index(p, o + 3 * R[:, 2])[2] == 1
  @test (o + 0.99 * R[:, 2]) in p && !((o + 1.01 * R[:, 2]) in p)
  @test fov(p) ≈ [4, 2]
  # selections: a reversed range keeps the voxel size, dropping the positive axis leaves spacing 0
  @test voxelsize(p[4:-1:1, 1:1]) == voxelsize(p)
  @test spacing(p[2, :]) == [0.0] && voxelsize(p[2, :]) == [2.0]
  # a range of one voxel keeps the spacing, whatever its step
  g = GridGeometry((4, 4))
  @test spacing(g[:, 1:3:1]) == [1, 1] && spacing(g[:, 1:3:4]) == [1, 3]
end

@testitem "GridGeometry: direction" tags = [:geometry] begin
  using StaticArrays
  # index axis 1 along +y, index axis 2 along -x: a rotation by 90 degrees
  D = [0 -1; 1 0]
  g = GridGeometry((3, 2); spacing=(1.0, 2.0), origin=(0.0, 0.0), direction=D)
  @test index_to_world(g, (2, 1)) == SVector(0.0, 1.0)
  @test index_to_world(g, (1, 2)) == SVector(-2.0, 0.0)
  @test world_to_index(g, (-2.0, 1.0)) == SVector(2.0, 2.0)
  # axiscoords is only defined for axes that run along the axes of the space
  @test_throws ArgumentError axiscoords(g, 1)
  # sheared, scaled and non-unit directions are refused, as are non-positive spacings
  @test_throws ArgumentError GridGeometry((2, 2); direction=[1 1; 0 1])
  @test_throws ArgumentError GridGeometry((2, 2); direction=[2 0; 0 2])
  @test_throws ArgumentError GridGeometry((2, 2); spacing=(-1.0, 1.0))
  @test_throws ArgumentError GridGeometry((2, 2); spacing=(0.0, 1.0))
  # a direction rounded to Float32 is accepted: its columns are orthonormal up to a few eps(Float32)
  c, s = Float32(cos(0.3)), Float32(sin(0.3))
  @test GridGeometry((2, 2); direction=[c -s; s c]) isa GridGeometry
end

@testitem "GridGeometry: indexing" tags = [:geometry] begin
  using StaticArrays
  g = GridGeometry((8, 6, 4); spacing=(0.5, 1.0, 2.0), origin=(1.0, 2.0, 3.0), space=RAS())
  # every selected voxel keeps its position: voxel k of the subgrid is voxel first + step (k - 1)
  for inds in ((2:3:8, 1:6, 4:-1:1), (8:-2:2, 3:3, 1:4))
    s = g[inds...]
    for k in CartesianIndices(size(s))
      full = ntuple(d -> inds[d][k[d]], 3)
      @test index_to_world(s, Tuple(k)) == index_to_world(g, full)
    end
    @test space(s) == RAS()
  end
  # a negative step flips the direction column instead of the spacing
  s = g[8:-2:2, :, 1:4]
  @test spacing(s) == SVector(1.0, 1.0, 2.0)
  @test TomoImages.direction(s)[:, 1] == SVector(-1.0, 0.0, 0.0)
  # dropping a dimension gives a slice that stays in the 3D space
  slice = g[:, 3, :]
  @test size(slice) == (8, 4)
  @test TomoImages.worlddims(slice) == 3
  for k in CartesianIndices(size(slice))
    @test index_to_world(slice, Tuple(k)) == index_to_world(g, (k[1], 3, k[2]))
  end
  @test_throws BoundsError g[0:2, :, :]
  # subgrid takes colons like indexing does
  @test TomoImages.subgrid(g, (:, 3, :)) == g[:, 3, :]
  # a geometry is indexed like an array: CartesianIndices and positions inside it
  @test CartesianIndices(g) == CartesianIndices((8, 6, 4))
  @test index_to_world(g, (1, 1, 1)) in g && index_to_world(g, (8, 6, 4)) in g
  # the voxels extend half a voxel beyond their centers along every axis
  @test (0.75, 2.0, 3.0) in g && !((0.5, 2.0, 3.0) in g)
end

@testitem "GridGeometry: isapprox" tags = [:geometry] begin
  g = GridGeometry((4, 4); spacing=(1.0, 1.0), origin=(0.0, 0.0), space=LPS())
  @test isapprox(g, GridGeometry((4, 4); origin=(0.0, 0.0), space=LPS()))
  # within a thousandth of the smallest spacing by default, or a given length
  @test isapprox(g, GridGeometry((4, 4); origin=(0.0005, 0.0), space=LPS()))
  @test !isapprox(g, GridGeometry((4, 4); origin=(0.01, 0.0), space=LPS()))
  @test isapprox(g, GridGeometry((4, 4); origin=(0.01, 0.0), space=LPS()); atol=0.02)
  # a different space is a different grid, even with the same numbers
  @test !isapprox(g, GridGeometry((4, 4); origin=(0.0, 0.0), space=RAS()))
  @test !isapprox(g, GridGeometry((4, 5); space=LPS()))
  # the same voxels described from the other corner: flipped direction, moved origin
  flipped = GridGeometry((4, 4); origin=(3.0, 0.0), direction=[-1 0; 0 1], space=LPS())
  @test !isapprox(g, flipped)
  @test isapprox(g[4:-1:1, :], flipped)
end
