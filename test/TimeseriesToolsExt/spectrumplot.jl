@testitem "SpectrumPlot" setup = [ToolsSetup] begin
    x = 0.1:0.1:12
    y = exp.(-(x .- 4) .^ 2) .+ exp.(-(x .- 8) .^ 2) .+ exp.(-(x .- 10) .^ 2)
    y = y .- minimum(y)

    f = Figure()
    ax = Axis(f[1, 1])
    TimeseriesMakie.spectrumplot!(
        ax, x, y, peaks = true, annotate = true,
        offset = (0, 3)
    )
    display(f)
end

@testitem "SpectrumPlot TimeseriesTools" setup = [ToolsSetup] begin
    t = 0.005:0.005:1.0e4
    x = colorednoise(t * u"s") * u"V"
    s = spectrum(x)
    xticks = exp10.(range(log10(1), log10(100), length = 5))

    f = Figure(size = (1000, 1000))
    uc = Makie.UnitfulConversion(u"s^-1"; units_in_label = false)
    ax = Axis(
        f[1, 1]; dim1_conversion = uc, xscale = log10, yscale = log10,
        xticks
    )
    TimeseriesMakie.spectrumplot!(
        s[10:end], peaks = false, annotate = false,
        nonnegative = true
    )

    TimeseriesMakie.spectrumplot!(
        x, peaks = false, annotate = false,
        nonnegative = true, linestyle = :dash
    )

    display(f)

    X = ToolsArray(
        [colorednoise(t[1:10:end] * u"s") .* i * u"V" for i in 1:10],
        Var(1:10)
    ) |>
        stack
    S = spectrum(X)
    f = Figure(size = (1000, 1000))
    ax = Axis(
        f[1, 1]; xscale = log10, yscale = log10,
        xticks
    )
    TimeseriesMakie.spectrumplot!(ax, S)
    display(f)

    TimeseriesMakie.plotspectrum(S)
end

@testitem "plotspectrum" setup = [ToolsSetup] begin
    using TimeseriesTools, CairoMakie, Unitful
    t = 0.005:0.005:1.0e5
    x = colorednoise(t * u"s") * u"V" # ::AbstractTimeseries

    f = Figure()
    ax = Axis(f[1, 1])
    S = powerspectrum(x, 0.001) # Second arguments sets frequency spacing
    plotspectrum!(ax, S)
    f

    # the default recipe reads the frequency lookup, so the axis spans frequencies
    S = ustripall(powerspectrum(colorednoise((0.005:0.005:1.0e4) * u"s") * u"V", 0.0005))
    f, ax, p = plot(S)
    tightlimits!(ax)
    @test ax isa Axis
    @test ax.finallimits.val.widths[1] ≈ 100 atol = 1.0e-2
end

@testitem "SpectrumPlot band" setup = [ToolsSetup] begin
    using Statistics
    f = 1.0:3.0
    s = [i * j for i in 1.0:3, j in 2:4] # medians 3, 6, 9
    band(width; kwargs...) = (p = spectrumplot(f, s; width, kwargs...).plot; (p.yl[], p.yu[]))

    # below and above the line
    @test band((1, 3)) == band(1 => 3) == ([2, 5, 8], [6, 9, 12])
    @test band((minimum, maximum)) == band(minimum => maximum) == ([2, 4, 6], [4, 8, 12])
    # the full width, for all frequencies or for each
    @test band(2) == band([2, 2, 2]) == ([2, 5, 8], [4, 7, 10])
    @test band(std) == ([2.5, 5, 7.5], [3.5, 7, 10.5])
    @test band(Any[2, 2, 2]) == band(2)
    @test all(all(isnan, b) for b in band(nothing))
    @test_throws "width" band((1, maximum))
    @test_throws "width" band(:wide)

    # on a log axis, a band that reaches zero or below ends under the smallest value
    S = ToolsArray(s, (𝑓(f), Var(1:3)))
    for width in (6, 20)
        g = plotspectrum(S; width)
        @test Makie.colorbuffer(g.figure) isa AbstractMatrix
        lower = minimum(last, g.plot.plots[1].converted[][1])
        @test 0 < lower < g.axis.finallimits[].origin[2]
    end
    p = spectrumplot(1:2, [0.0 0 9; 0 0 9]; average = mean, width = 6, axis = (; yscale = log10)).plot
    @test all(0 .< p.bandlower[] .< p.y[]) # below the line, too
    @test isempty(spectrumplot(Float64[], zeros(0, 2)).plot.y[])

    # labeled widths, as `map` returns for a spectrum, also with units
    for u in (1, u"s")
        S = ToolsArray(s .* u, (𝑓(f), Var(1:3)))
        w = map(maximum, eachrow(S)) # not the default band
        @test w isa ToolsArray
        for (width, plain) in ((w, maximum), (Any[w...], maximum), ((map(minimum, eachrow(S)), map(maximum, eachrow(S))), (minimum, maximum))), plotfunc in (plotspectrum, spectrumplot)
            p = plotfunc(S; width)
            @test Makie.colorbuffer(p) isa AbstractMatrix
            @test (p.plot.yl[], p.plot.yu[]) == band(plain)
        end
    end
    S = ToolsArray(s .* u"s", (𝑓(f), Var(1:3)))
    p = plotspectrum(S; width = 2000u"ms").plot
    @test (p.yl[], p.yu[]) == band(2)
    @test minimum(band(20)[1]) == -7 # a linear axis shows the whole band
    @test minimum(last, spectrumplot(f, s; width = 20).plot.plots[1].converted[][1]) == -7

    S = Observable(s) # one spectrum has a ribbon if it replaces several
    p = spectrumplot(f, S; width = 2).plot
    S[] = s[:, 1:1]
    @test (vec(p.yl[]), vec(p.yu[])) == ([1, 3, 5], [3, 5, 7])

    @test_throws "DimensionError" band(2u"V")
    g = spectrumplot(f * u"Hz", s * u"V"; width = 2000u"mV")
    @test (g.plot.yl[], g.plot.yu[]) == band(2)
    g = spectrumplot(f * u"Hz", s[:, 1] * u"V"; width = 2) # one spectrum has no ribbon
    p = spectrumplot!(g.axis, f * u"Hz", s[:, 2] * u"V")
    Makie.colorbuffer(g)
    @test [q.plots[1].converted[][1] for q in (g.plot, p)] == [Point2.(f, s[:, i]) for i in 1:2]
end

@testitem "plotspectrum labels" setup = [ToolsSetup] begin
    # `plotspectrum` keeps the labels that the axis has
    S = ToolsArray([1, 1, 5, 1, 1.0], 𝑓(1.0:5))
    ax = plotspectrum(S).axis
    @test (ax.xlabel[], ax.ylabel[]) == ("Frequency", "Spectral density")
    ax = plotspectrum(S; axis = (; xlabel = "Mine")).axis
    @test (ax.xlabel[], ax.ylabel[]) == ("Mine", "Spectral density")
    ax = Axis(Figure()[1, 1]; ylabel = rich("Power"))
    plotspectrum!(ax, S)
    @test (ax.xlabel[], ax.ylabel[]) == ("Frequency", rich("Power"))
end

@testitem "Reused spectrum labels" setup = [ToolsSetup] begin
    f = Figure()
    ax = Axis(f[1, 1])
    x = [1.0, 2, 3]
    voltage = ToolsArray(x * u"V", 𝑓(x * u"Hz"))
    current = ToolsArray(x * u"A", 𝑓(x * u"kHz"))
    plotspectrum!(ax, voltage)
    empty!(ax)
    plotspectrum!(ax, current)
    Makie.colorbuffer(f)
    @test (ax.xlabel[], ax.ylabel[]) == ("Frequency (kHz)", "Spectral density (A)")

    ax.xlabel = "Frequency (custom)"
    empty!(ax)
    plotspectrum!(ax, voltage)
    @test (ax.xlabel[], ax.ylabel[]) == ("Frequency (custom)", "Spectral density (V)")
    ax = Axis(f[1, 2]; ylabel = "Spectral density (A)")
    plotspectrum!(ax, voltage)
    @test ax.ylabel[] == "Spectral density (A)"
end

@testitem "Log spectrum without DC" setup = [ToolsSetup] begin
    s = [1.0e-28 1 1; 1 3 5; 2 4 6; 3 5 7]
    for width in (6, 8)
        g = spectrumplot(0:3, s; width, axis = (; yscale = log10))
        Makie.colorbuffer(g)
        @test g.plot.x[] == 1:3
        @test g.plot.bandlower[][1] ≈ 0.5 # half the smallest positive observation at 1:3
        @test g.axis.finallimits[].origin[2] > 0.1
    end
end

@testitem "Invalid spectrum widths" setup = [ToolsSetup] begin
    s = [1.0 3; 2 4; 3 5]
    band(width) = spectrumplot(1:3, s; width).plot.yl[]
    for width in (extrema, x -> -1, x -> "bad", [-2, 1, -3], [1, 2], -1, (-1, 2), (maximum, minimum), :none, Makie.automatic)
        @test_throws "ArgumentError: `width`" band(width)
    end
    for width in (false, nothing)
        @test all(isnan, band(width))
    end
end

@testitem "Spectrum bands with NaN gaps" setup = [ToolsSetup] begin
    using Statistics
    for gap in ([NaN, NaN, NaN], [2, NaN, 6])
        s = repeat([2.0 4 6], 6, 1)
        s[3, :] = gap
        # The other rows have mean 4 and sample standard deviation 2.
        for (width, half) in ((std, 1), ((minimum, maximum), 2), ([2, 2, NaN, 2, 2, 2], 1))
            @test begin
                g = spectrumplot(1:6, s; width, average = mean)
                Makie.colorbuffer(g)
                g.plot.x[] == [1, 2, 4, 5, 6] &&
                    g.plot.yl[] == fill(4 - half, 5) && g.plot.yu[] == fill(4 + half, 5)
            end
        end
    end
    # The band can also have a gap while the line is continuous.
    @test begin
        s = repeat([2.0 4 6], 3, 1)
        g = spectrumplot(1:3, s; width = ([2, NaN, 2], [6, 6, NaN]))
        Makie.colorbuffer(g)
        isequal(g.plot.yl[], [2, NaN, 2]) && isequal(g.plot.yu[], [6, 6, NaN])
    end
end
