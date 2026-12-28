@testitem "Tools spike recipes" setup = [ToolsSetup] begin
    # a binary Neuron × Time spike train as a labelled ToolsArray (Var stands in for the neuron axis)
    nN, nT = 8, 100
    A = [rand() < 0.1 for _ in 1:nN, _ in 1:nT]

    # A `𝑡` lookup usually carries units in TimeseriesTools, so cover both; the recipes bin and
    # compare times arithmetically, which is where a bare `0` or `one` would break.
    for ts in (0.1:0.1:(0.1nT), (0.1:0.1:(0.1nT))u"s")
        S = ToolsArray(A, (Var(1:nN), 𝑡(ts)))

        p = TimeseriesMakie.spikeraster(S).plot          # → real spike times via the 𝑡 lookup
        @test p isa TimeseriesMakie.SpikeRaster
        @test length(p.xs[]) == count(A)

        p = TimeseriesMakie.psth(S; binwidth = oneunit(eltype(ts))).plot
        @test p isa TimeseriesMakie.PSTH
        @test sum(p.ys[]) > 0

        p = TimeseriesMakie.ratemap(S; binwidth = 5).plot
        @test p isa TimeseriesMakie.RateMap
        @test size(p.Z[]) == (nT ÷ 5, nN)
    end

    ts = (1:3)u"s"
    S = ToolsArray(Bool[1 0 1; 0 0 0], (Var([10, 20]), 𝑡(ts)))
    for spikes in (S, permutedims(S))
        @test spikeraster(spikes; sortby = first).plot.ys[] == [2, 2]
    end
    drawn(p) = only(p.plot.plots).converted[]
    @test drawn(spikeraster(ts, [1, 2, 1])) == (Point2.(1:3, [1, 2, 1]),)
    @test drawn(ratemap(ts, parent(S)))[3] == permutedims(parent(S))
    @test_throws "DimensionError" ratemap(Quantity{Float64}[1u"s", 2000u"ms", 3u"s"], parent(S)) # not at 1, 2000, and 3
end

@testitem "Tools spike trains" setup = [ToolsSetup] begin
    import TimeseriesMakie: spikeraster, psth, ratemap

    # a spike train holds `true` at its spike times; the times are drawn, not the values
    for u in (1, u"s")
        a, b = spiketrain([1.5, 2.5, 7.0] .* u), spiketrain([3.0, 4.0] .* u)
        p = spikeraster([a, b]).plot
        @test ustrip.(p.xs[]) == [1.5, 2.5, 7.0, 3.0, 4.0]
        @test p.ys[] == [1, 1, 1, 2, 2]
        p = psth(a; binwidth = 1.0 * u, normalization = :count).plot
        @test extrema(p.xs[]) == (2.0, 7.0)
        @test sum(p.ys[]) == 3
    end
    binned = ToolsArray([true, false, true], 𝑡(0.1:0.1:0.3))
    @test spikeraster([binned]).plot.xs[] ≈ [0.1, 0.3]
    @test sum(psth(binned; normalization = :count).plot.ys[]) == 2

    # neurons are numbered from 1, whatever their labels
    A = Bool[0 1 0; 1 0 0; 0 0 1] # Neuron × Time
    for l in ([10, 40, 20], [:a, :b, :c])
        S = ToolsArray(A, (Var(l), 𝑡(1:3)))
        @test spikeraster(S).plot.ys[] == [2, 1, 3]
        @test ratemap(S).plot.ys[] == 1:3
        @test spikeraster(ToolsArray([[2.0], [1.0], [3.0]], Var(l))).plot.ys[] == 1:3
    end
end
