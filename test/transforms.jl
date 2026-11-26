@testitem "AffineTransform" tags = [:transforms] begin
  using StaticArrays
  struct Scanner <: AbstractSpace end
  # 90 degrees about z and a shift: exact in floating point
  t = AffineTransform([0 -1 0; 1 0 0; 0 0 1], [0, 0, 120]; source=LPS(), target=Scanner())
  @test t((1.0, 0.0, 0.0)) == SVector(0.0, 1.0, 120.0)
  @test source(t) == LPS() && target(t) == Scanner()
  @test isbits(t)
  # the inverse swaps the spaces and undoes the map
  ti = inv(t)
  @test source(ti) == Scanner() && target(ti) == LPS()
  @test ti(t((1.0, 2.0, 3.0))) == SVector(1.0, 2.0, 3.0)
  # compose applies the first transform, then the second
  c = TomoImages.compose(ti, t)
  @test source(c) == LPS() && target(c) == LPS()
  @test c((1.0, 2.0, 3.0)) == SVector(1.0, 2.0, 3.0)
  # composing transforms whose spaces do not chain is an error
  @test_throws ArgumentError TomoImages.compose(t, t)
  # Base's composition operator
  @test (ti ∘ t)((1.0, 2.0, 3.0)) == c((1.0, 2.0, 3.0))
end

@testitem "LPS and RAS" tags = [:transforms] begin
  using StaticArrays
  t = transform_between(LPS(), RAS())
  @test t((1.0, 2.0, 3.0)) == SVector(-1.0, -2.0, 3.0)
  @test transform_between(RAS(), LPS())(t((1.0, 2.0, 3.0))) == SVector(1.0, 2.0, 3.0)
  # a geometry written in RAS describes the same voxels: every voxel center maps to its RAS position
  g = GridGeometry((4, 3, 2); spacing=(0.5, 1.0, 2.0), origin=(1.0, 2.0, 3.0), space=LPS())
  h = transform_geometry(g, t)
  @test space(h) == RAS()
  for i in CartesianIndices(size(g))
    @test index_to_world(h, Tuple(i)) == t(index_to_world(g, Tuple(i)))
  end
  @test_throws ArgumentError transform_geometry(h, t)
  # the result keeps the element type of the grid; the keyword chooses another
  g32 = GridGeometry((4, 3, 2); spacing=(0.5f0, 1.0f0, 2.0f0), origin=(1.0f0, 2.0f0, 3.0f0), space=LPS())
  h32 = transform_geometry(g32, t)
  @test eltype(h32) == Float32
  @test index_to_world(h32, (2, 3, 1)) == t(index_to_world(g32, (2, 3, 1)))
  @test eltype(transform_geometry(g32, t; eltype=Float64)) == Float64
  @inferred transform_geometry(g32, t)
  # also when the transform is the one in the lower precision
  t32 = AffineTransform(Float32[-1 0 0; 0 -1 0; 0 0 1], zeros(Float32, 3); source=LPS(), target=RAS())
  @test eltype(transform_geometry(g, t32)) == Float64
  # only rotations and reflections keep a grid a grid
  shear = AffineTransform([1 0.5 0; 0 1 0; 0 0 1], zeros(3); source=LPS(), target=RAS())
  @test_throws ArgumentError transform_geometry(g, shear)
end
