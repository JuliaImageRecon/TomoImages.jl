using Documenter, Literate, TomoImages
# loaded before makedocs, so that the methods of the extensions are documented
using ImageGeoms, ImagePhantoms

# Examples are Literate scripts in literate/<section>/, rendered to src/generated/<section>/
# and run when the documentation is built.
const LITERATE = joinpath(@__DIR__, "literate")
const GENERATED = joinpath(@__DIR__, "src", "generated")
for dir in readdir(LITERATE), file in filter(endswith(".jl"), readdir(joinpath(LITERATE, dir)))
  Literate.markdown(joinpath(LITERATE, dir, file), joinpath(GENERATED, dir); documenter=true)
end

DocMeta.setdocmeta!(TomoImages, :DocTestSetup, :(using TomoImages); recursive=true)

makedocs(;
  modules=[TomoImages, Base.get_extension(TomoImages, :TomoImagesImageGeomsExt),
           Base.get_extension(TomoImages, :TomoImagesImagePhantomsExt)],
  sitename="TomoImages.jl",
  pagesonly=true,
  checkdocs=:exports,
  authors="Niklas Hackelberg and contributors",
  repo=Remotes.GitHub("JuliaImageRecon", "TomoImages.jl"),
  format=Documenter.HTML(;
    prettyurls=get(ENV, "CI", "false") == "true",
    canonical="https://JuliaImageRecon.github.io/TomoImages.jl",
    edit_link="main",
    collapselevel=1,
  ),
  # Diátaxis: tutorials to learn, how-to guides for tasks, explanation for understanding,
  # reference for looking things up
  pages=[
    "Home" => "index.md",
    "Getting Started" => "generated/examples/getting_started.md",
    "Tutorials" => [
      "Explore a Tomographic Image" => "generated/tutorials/explore.md",
      "Overlay Images from Two Modalities" => "generated/tutorials/overlay.md",
      "Analyze a Dynamic Image" => "generated/tutorials/dynamic.md",
      "Measure a Tracer in Segmented Organs" => "generated/tutorials/segmentations.md",
    ],
    "How-To Guides" => [
      "Wrap a Reconstruction in a TomoImage" => "generated/howto/reconstruction.md",
      "Define a Space" => "generated/howto/define_space.md",
      "Write a Resampler" => "generated/howto/write_resampler.md",
      "Produce a Segmentation" => "generated/howto/produce_segmentation.md",
      "Simulate Data Without the Inverse Crime" => "generated/howto/inverse_crime.md",
      "Place the Frames of a Moving Object" => "generated/howto/moving_object.md",
    ],
    "Explanation" => [
      "Grids, Spaces and Transforms" => "generated/explanation/conventions.md",
      "Segments and Layers" => "generated/explanation/segmentations.md",
    ],
    "Reference" => [
      "Spaces and Grids" => "api/grids.md",
      "Transforms" => "api/transforms.md",
      "Images" => "api/images.md",
      "Resampling" => "api/resampling.md",
      "Segmentations" => "api/segmentations.md",
      "ImageGeoms and ImagePhantoms" => "api/extensions.md",
      "Conventions of Formats and Packages" => "generated/reference/formats.md",
      "Related Packages" => "related.md",
    ],
  ],
)

deploydocs(repo="github.com/JuliaImageRecon/TomoImages.jl.git", devbranch="main", push_preview=true)
