using PhysiCellECMCreator, CSV, DataFrames, LightXML

# 20 x 20 grid of voxel centers at -380, -340, ..., 380 in both x and y
const config_dict = Dict("x_min" => -400.0, "x_max" => 400.0, "y_min" => -400.0, "y_max" => 400.0, "dx" => 40.0, "dy" => 40.0)
const grid_centers = collect(-380.0:40.0:380.0)
const expected_columns = ["x", "y", "z", "ecm_density", "ecm_orientation_x", "ecm_orientation_y"]

function generateFromXMLString(xml_string::String; config::Dict{String,Float64}=config_dict)
    dir = mktempdir()
    path_to_xml = joinpath(dir, "ecm.xml")
    write(path_to_xml, xml_string)
    path_to_csv = joinpath(dir, "ecm.csv")
    generateICECM(path_to_xml, path_to_csv, config)
    return CSV.read(path_to_csv, DataFrame)
end

findRow(df::AbstractDataFrame, x::Real, y::Real) = only(findall((df.x .== x) .& (df.y .== y)))

const everywhere_layer = """
    <layer ID="1">
        <patch_collection type="everywhere">
            <patch ID="1"><density>0.2</density><orientation>random</orientation><anisotropy>0.0</anisotropy></patch>
        </patch_collection>
    </layer>
"""

discPatch(id, x0, y0, r, density, anisotropy) = """
            <patch ID="$(id)"><x0>$(x0)</x0><y0>$(y0)</y0><a>$(r)</a><b>$(r)</b><density>$(density)</density><orientation>random</orientation><anisotropy>$(anisotropy)</anisotropy></patch>
"""

discLayer(id, patches...) = """
    <layer ID="$(id)">
        <patch_collection type="elliptical_disc">
$(join(patches))
        </patch_collection>
    </layer>
"""

@testset "templates" begin
    dir = mktempdir()
    for monolayer in [false, true]
        path_to_folder = joinpath(dir, monolayer ? "monolayer" : "multilayer")
        createICECMXMLTemplate(path_to_folder; monolayer=monolayer)
        path_to_xml = joinpath(path_to_folder, "ecm.xml")
        @test isfile(path_to_xml)
        path_to_csv = joinpath(dir, monolayer ? "monolayer.csv" : "multilayer.csv")
        generateICECM(path_to_xml, path_to_csv, config_dict)
        df = CSV.read(path_to_csv, DataFrame)
        @test names(df) == expected_columns
        @test size(df, 1) == length(grid_centers)^2
        @test sort(unique(df.x)) == grid_centers
        @test sort(unique(df.y)) == grid_centers
        @test all(df.z .== 0.0)
        @test all(0.0 .<= df.ecm_density .<= 1.0)
        @test all(isfinite, df.ecm_orientation_x) && all(isfinite, df.ecm_orientation_y)
        if monolayer
            # every region of the monolayer template has anisotropy 0.3, and fiber orientations are scaled unit vectors
            @test all(isapprox.(hypot.(df.ecm_orientation_x, df.ecm_orientation_y), 0.3; atol=1e-6))
        end
    end
end

@testset "layers set density and higher layers overwrite lower ones" begin
    xml_string = """
    <ic_ecm>
    $(everywhere_layer)
    $(discLayer(2, discPatch(1, 0.0, 0.0, 100.0, 0.9, 1.0)))
    </ic_ecm>
    """
    df = generateFromXMLString(xml_string)
    @test names(df) == expected_columns
    @test size(df, 1) == length(grid_centers)^2
    in_disc = df.x .^ 2 .+ df.y .^ 2 .<= 100.0^2
    @test sum(in_disc) == 16 # voxel centers at ±20 and ±60 in both x and y
    @test all(df.ecm_density[in_disc] .== 0.9)
    @test all(df.ecm_density[.!in_disc] .== 0.2)
    @test all(isapprox.(hypot.(df.ecm_orientation_x[in_disc], df.ecm_orientation_y[in_disc]), 1.0; atol=1e-12))
    @test all(df.ecm_orientation_x[.!in_disc] .== 0.0)
    @test all(df.ecm_orientation_y[.!in_disc] .== 0.0)

    # the same two overlapping discs are allowed on different layers, and the higher layer wins
    xml_string = """
    <ic_ecm>
    $(everywhere_layer)
    $(discLayer(2, discPatch(1, 0.0, 0.0, 100.0, 0.5, 0.0)))
    $(discLayer(3, discPatch(1, 60.0, 0.0, 100.0, 0.7, 0.0)))
    </ic_ecm>
    """
    df = generateFromXMLString(xml_string)
    @test df.ecm_density[findRow(df, 20.0, 20.0)] == 0.7 # inside both discs
    @test df.ecm_density[findRow(df, -60.0, 20.0)] == 0.5 # inside only the first disc
    @test df.ecm_density[findRow(df, 140.0, 20.0)] == 0.7 # inside only the second disc
    @test df.ecm_density[findRow(df, 300.0, 300.0)] == 0.2 # inside neither
end

@testset "invalid layouts" begin
    # overlapping patches within one layer
    xml_string = """
    <ic_ecm>
    $(everywhere_layer)
    $(discLayer(2, discPatch(1, 0.0, 0.0, 100.0, 0.5, 0.0), discPatch(2, 60.0, 0.0, 100.0, 0.7, 0.0)))
    </ic_ecm>
    """
    @test_throws AssertionError generateFromXMLString(xml_string)

    # voxels left without ECM
    xml_string = """
    <ic_ecm>
    $(discLayer(1, discPatch(1, 0.0, 0.0, 100.0, 0.5, 0.0)))
    </ic_ecm>
    """
    @test_throws AssertionError generateFromXMLString(xml_string)
end

@testset "z0" begin
    xml_string = "<ic_ecm>$(everywhere_layer)</ic_ecm>"
    df = generateFromXMLString(xml_string)
    @test all(df.z .== 0.0)
    config_with_z0 = merge(config_dict, Dict("z0" => 15.0))
    df = generateFromXMLString(xml_string; config=config_with_z0)
    @test all(df.z .== 15.0)
end

@testset "rotation parsing" begin
    function parseRotationString(value::Union{Nothing,String}, units::Union{Nothing,String}=nothing)
        e_patch = new_element("patch")
        if !isnothing(value)
            e_rotation = new_child(e_patch, "rotation")
            set_content(e_rotation, value)
            isnothing(units) || set_attribute(e_rotation, "units", units)
        end
        return PhysiCellECMCreator.parseRotation(e_patch)
    end
    @test parseRotationString(nothing) == 0.0
    @test parseRotationString("30") ≈ π / 6
    @test parseRotationString("-45", "deg") ≈ -π / 4
    @test parseRotationString("1.5", "rad") ≈ 1.5
    @test parseRotationString("1.5", "radians") ≈ 1.5
    @test parseRotationString("pi") ≈ π
    @test parseRotationString("π") ≈ π
    @test parseRotationString("pi/6") ≈ π / 6
    @test parseRotationString(" π / 6 ") ≈ π / 6
    @test parseRotationString("2pi/3") ≈ 2π / 3
    @test parseRotationString("2*pi/3", "rad") ≈ 2π / 3
    @test parseRotationString("-pi/2") ≈ -π / 2
    @test parseRotationString("+pi/4") ≈ π / 4
    @test parseRotationString("0.5pi") ≈ π / 2
    @test parseRotationString(".5*π", "radians") ≈ π / 2
    @test_throws AssertionError parseRotationString("pi/6", "deg")
    @test_throws ArgumentError parseRotationString("pi^2")
    @test_throws ArgumentError parseRotationString("pi/0")
    @test_throws ArgumentError parseRotationString("pi*2")
    @test_throws ArgumentError parseRotationString("sqrt(pi)")
    @test_throws ArgumentError parseRotationString("thirty")

    # rotation text is parsed, never evaluated as code
    marker = joinpath(mktempdir(), "should_not_exist")
    @test_throws ArgumentError parseRotationString("(run(`touch $(marker)`); pi)")
    @test !isfile(marker)
end

@testset "ellipse with shell uses the rotation for the shell orientation" begin
    # 61 x 61 grid of voxel centers at -600, -580, ..., 600 so that voxel centers sit on both axes
    config = Dict("x_min" => -610.0, "x_max" => 610.0, "y_min" => -610.0, "y_max" => 610.0, "dx" => 20.0, "dy" => 20.0)
    # rotating by pi/2 puts the long axis (a) along y: the interior is x^2/200^2 + y^2/400^2 <= 1
    xml_string = """
    <ic_ecm>
        <layer ID="1">
            <patch_collection type="ellipse_with_shell">
                <patch ID="1">
                    <x0>0.0</x0><y0>0.0</y0><a>400.0</a><b>200.0</b><rotation>pi/2</rotation><thickness>100.0</thickness>
                    <interior><density>0.1</density><orientation>random</orientation><anisotropy>0.0</anisotropy></interior>
                    <shell><density>0.5</density><orientation>perpendicular</orientation><anisotropy>1.0</anisotropy></shell>
                    <exterior><density>0.9</density><orientation>random</orientation><anisotropy>0.0</anisotropy></exterior>
                </patch>
            </patch_collection>
        </layer>
    </ic_ecm>
    """
    df = generateFromXMLString(xml_string; config=config)
    @test df.ecm_density[findRow(df, 0.0, 0.0)] == 0.1
    @test df.ecm_density[findRow(df, 0.0, 560.0)] == 0.9

    # in the shell on the short axis, perpendicular fibers point along x
    row = findRow(df, 260.0, 0.0)
    @test df.ecm_density[row] == 0.5
    @test isapprox(abs(df.ecm_orientation_x[row]), 1.0; atol=1e-4)
    @test abs(df.ecm_orientation_y[row]) < 1e-4

    # in the shell on the long axis, perpendicular fibers point along y
    row = findRow(df, 0.0, 440.0)
    @test df.ecm_density[row] == 0.5
    @test abs(df.ecm_orientation_x[row]) < 1e-4
    @test isapprox(abs(df.ecm_orientation_y[row]), 1.0; atol=1e-4)
end

@testset "supported patch types and elements" begin
    @test PhysiCellECMCreator.supportedPatchTypes() == ["everywhere", "ellipse", "elliptical_disc", "ellipse_with_shell"]
    elements = PhysiCellECMCreator.supportedPatchTextElements.(PhysiCellECMCreator.supportedPatchTypes())
    @test length(elements) == 4
    @test all("rotation" in e for e in elements[2:end])
    @test !("rotation" in elements[1])
end
