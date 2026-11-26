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
      @test eltype(g) == T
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
    end
  end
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
