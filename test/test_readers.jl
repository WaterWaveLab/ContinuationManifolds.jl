# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module ReaderTests

using Aqua
using ContinuationManifolds
using Documenter
using ExplicitImports
using Test
using WaterWaveTestSuite

@testset "Aqua and ExplicitImports quality checks" begin
    Aqua.test_all(ContinuationManifolds; ambiguities = false, persistent_tasks = false)
    @test isempty(Test.detect_ambiguities(ContinuationManifolds))
    @test check_no_implicit_imports(ContinuationManifolds) === nothing
    @test check_no_stale_explicit_imports(ContinuationManifolds) === nothing
end

@testset "Every exported symbol has a docstring with an example" begin
    @test :Atlas2D in names(ContinuationManifolds)
    @test :AtlasKD in names(ContinuationManifolds)
    @test :KrauskopfOsingaAlgorithm in names(ContinuationManifolds)
    @test :EquilibriumManifoldChart in names(ContinuationManifolds)
    @test :PeriodicManifoldChart in names(ContinuationManifolds)
    @test :TorusCollocationProblem in names(ContinuationManifolds)
    @test :ArnoldTongueProblem in names(ContinuationManifolds)
    @test :ManifoldMesh in names(ContinuationManifolds)
    help = check_help(ContinuationManifolds)
    @test isempty(help.data.absent)
    @test passed(help)
end

@testset "Doctests across the entire module pass" begin
    @test mktempdir() do root
        mkdir(joinpath(root, "src"))
        format = Documenter.HTML(edit_link = nothing, disable_git = true)
        Documenter.makedocs(; root, format, sitename = "ContinuationManifolds",
                            remotes = nothing, doctest = :only,
                            modules = [ContinuationManifolds])
        true
    end
end

@testset "Compact one-line display of core types" begin
    m = ManifoldMesh([0.0 1.0 0.0; 0.0 0.0 1.0; 0.0 0.0 0.0], [1, 2, 3], [3], [:triangle])
    @test occursin("ManifoldMesh", string(m))
    @test occursin("Atlas2D", string(Atlas2D()))
    @test occursin("AtlasKD", string(AtlasKD(3)))
    @test occursin("PolygonCell", string(init_enclosing_polygon(1.0)))
    @test occursin("PolytopeCell", string(init_enclosing_cube(3, 1.0)))
    @test occursin("KrauskopfOsingaAlgorithm", string(KrauskopfOsingaAlgorithm()))
    @test occursin("MultiIndexTable", string(MultiIndexTable(2, 3)))
end

@testset "Runnable Julia blocks in repository guides" begin
    root = pkgdir(ContinuationManifolds)
    for page in ("README.md", "AGENTS.md")
        path = joinpath(root, page)
        isfile(path) || continue
        text = read(path, String)
        blocks = [m[1] for m in eachmatch(r"```julia\n(.*?)```"s, text)
                  if !occursin("Pkg.", m[1])]
        isempty(blocks) && continue
        session = Module()
        for blk in blocks
            include_string(session, blk, page)
        end
        @test true
    end
end

end
