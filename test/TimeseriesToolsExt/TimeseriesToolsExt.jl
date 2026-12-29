@testsnippet ToolsSetup begin
    using CairoMakie
    using DSP
    using Unitful
    using TimeseriesMakie
    using TimeseriesTools
    import TimeseriesTools: Timeseries
end

@testitem "Tools default" setup = [ToolsSetup] begin
    # `plottype` picks the recipe from the array's dimensionality
    x = colorednoise(0.1:0.1:12)
    p = plot(x)
    @test p.plot isa Makie.Lines

    x = Timeseries(randn(1000, 2), 0.01:0.01:10, 1:2)
    @test (@test_nowarn plot(x)).plot isa Makie.Heatmap
    # a lookup that is not contiguous still reaches the heatmap
    x = Timeseries(randn(1000, 2), 0.01:0.01:10, [1, 3])
    @test (@test_nowarn plot(x)).plot isa Makie.Heatmap

    # a spectrum is one-dimensional, so it reaches `lines` like a series does
    fs = 1000
    ts = Timeseries(sin.(2π * 50 .* range(0, 1, length = fs + 1)), range(0, 1, length = fs + 1))
    @test (@test_nowarn lines(powerspectrum(ts, fs / 100))).plot isa Makie.Lines
end

@testitem "Tools compatibility" setup = [ToolsSetup] begin
    # * Traces
    x = ToolsArray([colorednoise(0.1:0.1:12) for i in 1:6], Var(1:6)) |> stack
    p = @test_nowarn TimeseriesMakie.traces(decompose(x)...)
    @test p.plot isa Traces
    p = @test_nowarn TimeseriesMakie.traces(x)
    @test p.plot isa Traces
    # the conversion hands back both lookups and a plain matrix
    pargs = Makie.convert_arguments(Traces, x)
    @test pargs[1] == lookup(x, 1) |> collect
    @test pargs[2] == lookup(x, 2) |> collect
    @test pargs[3] isa Matrix

    # a multivariate unitful spectrum, stripped, on log axes
    t = 0.005:0.005:1.0e3
    U = ToolsArray([colorednoise(t * u"s") .* i * u"V" for i in 1:4], Var(1:4)) |> stack
    S = ustripall(spectrum(U)[2:10:end, :])
    f = Figure()
    ax = Axis(f[1, 1], xscale = log10, yscale = log10)
    @test_nowarn TimeseriesMakie.traces!(ax, S; colormap = :turbo)

    # * Kinetic
    x = ToolsArray(sin.(0.1:0.1:12), 𝑡(0.1:0.1:12))
    p = @test_nowarn TimeseriesMakie.kinetic(x)
    @test p.plot isa Kinetic

    # * Shadows
    y = x .^ 2
    z = y .* x
    p = @test_nowarn TimeseriesMakie.shadows(x, y, z)
    @test p.plot isa Shadows
    X = ToolsArray([x, y, z], Var(1:3)) |> stack
    p = @test_nowarn TimeseriesMakie.shadows(X)
    @test p.plot isa Shadows

    # `shadows!` with a ToolsArray matrix
    t = 0:0.1:10
    x2 = ToolsArray(sin.(t), 𝑡(t))
    y2 = x2 .^ 2
    z2 = y2 .* x2
    mat = hcat(parent(x2), parent(y2), parent(z2))
    Xmat = ToolsArray(mat, (𝑡(t), Var([:x, :y, :z])))
    f = Figure()
    ax = Axis3(f[1, 1])
    p = @test_nowarn shadows!(ax, Xmat; color = :gray, linewidth = 0.1)
    @test p isa Shadows

    # * Trail
    p = @test_nowarn TimeseriesMakie.trail(x, y)
    @test p.plot isa Trail
    p = @test_nowarn TimeseriesMakie.trail(x, y, z)
    @test p.plot isa Trail

    # * Trajectory
    p = @test_nowarn TimeseriesMakie.trajectory(x, y)
    @test p.plot isa Trajectory
    @test length(p.plot.parsed_color[]) == length(x) # an error in a node shows only when it is read
    p = @test_nowarn TimeseriesMakie.trajectory(x, y, z)
    @test p.plot isa Trajectory
    @test length(p.plot.parsed_color[]) == length(x)
end

@testitem "Traces with units" setup = [ToolsSetup] begin
    using Unitful
    Z = [1000.0 1500; 2000 2500; 3000 3500]
    points(p) = reshape(p.final_x[], 4, 2)[1:3, :] # without the `NaN` between the traces
    series(; t = 1, z = 1, v = 1) = ToolsArray(Z .* z, (𝑡((1:3) .* t), Var([10, 20] .* v)))

    # the units of the times and the values reach their axes; those of the labels do not
    for v in (1, u"m")
        fap = traces(series(; t = u"s", z = u"V", v))
        Makie.colorbuffer(fap)
        @test points(fap.plot) == Point2.(1:3, Z)
        @test string(fap.axis.dim1_conversion[].unit[]) == "s"
        @test string(fap.axis.dim2_conversion[].unit[]) == "V"
        @test filter(!isnan, fap.plot.final_color[]) == [10, 10, 10, 20, 20, 20]
    end
    fap = traces(series(; t = u"s"))
    Makie.colorbuffer(fap)
    @test points(fap.plot) == Point2.(1:3, Z)
    fap = traces(series(; z = u"V"))
    Makie.colorbuffer(fap)
    @test points(fap.plot) == Point2.(1:3, Z)

    # Makie may show another unit (km here); a `spacing` still counts in the unit of the values
    for spacing in (5000, 5000u"m", 5u"km")
        fap = traces(series(; z = u"m"); spacing)
        Makie.colorbuffer(fap)
        @test string(fap.axis.dim2_conversion[].unit[]) == "km"
        @test points(fap.plot) ≈ Point2.(1:3, (Z .+ [0 5000]) ./ 1000)
    end
    p = traces(series(; z = u"m"); spacing = :even).plot
    @test p.stacked_Z[] ≈ (Z .+ [0 -2500]) ./ 1000

    # the arguments also work one by one, and when they are updated
    S = Observable(Z .* u"V")
    p = traces((1:3)u"s", [:a, :b], S).plot
    S[] = 2Z .* u"V"
    @test points(p) == Point2.(1:3, 2Z)
end

@testitem "Unitless traces on converted axes" setup = [ToolsSetup] begin
    using Makie.Dates
    Z = [1.0 3; 2 4; 3 5]
    S = ToolsArray(Z, (𝑡(1:3), Var(1:2)))
    dates = DateTime(2026) .+ Hour.(1:3)
    for (x, y) in (((1:3)u"s", 1:3), (1:3, (1:3)u"V"), (dates, 1:3)), first in (true, false)
        @test begin
            f = Figure()
            ax = Axis(f[1, 1])
            first && lines!(ax, x, y)
            p = traces!(ax, S; spacing = 1)
            first || lines!(ax, x, y)
            Makie.colorbuffer(f)
            p.final_x[][[1, 3, 5, 7]] == Point2.([1, 3, 1, 3], [1, 3, 4, 6])
        end
    end
end
