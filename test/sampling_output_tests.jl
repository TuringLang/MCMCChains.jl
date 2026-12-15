import AbstractMCMC
import StatsPlots

@testset "SamplingOutputChains" begin
    if pkgversion(AbstractMCMC) >= v"5.18.0"
        draws = [(x = [i, j],) for i = 1:3, j = 1:2]
        chain = SamplingOutputChains(AbstractMCMC.SamplingOutput(draws; iterations = 3:2:7))
        selected = chain[[begin, end], 2]

        @test size(selected) == (2, 1)
        @test range(selected) == [3, 7]
        @test selected[2, 1] === draws[3, 2]
        @test parent(selected.output.samples) === draws

        parts = [chain[:, 1], chain[:, 2]]
        @test AbstractMCMC.chainscat(parts...) isa SamplingOutputChains
        @test AbstractMCMC.chainsstack(parts) isa SamplingOutputChains

        draws = [(x = Float64(i + j),) for i = 1:20, j = 1:2]
        chain =
            SamplingOutputChains(AbstractMCMC.SamplingOutput(draws; iterations = 3:2:41))
        rows = [1; 2:2:20]
        selected = chain[rows, 2]
        @test summarystats(selected).nt.mean == [mean(getproperty.(draws[rows, 2], :x))]
        @test occursin("11 draws per chain", sprint(show, MIME"text/plain"(), selected))
        trace = StatsPlots.plot(selected, :x; seriestype = :traceplot)
        @test first(trace.series_list)[:x] == (3:2:41)[rows]
        numeric = Chains(selected)
        @test quantile(selected; q = [0.5]).nt == quantile(numeric; q = [0.5]).nt
        mktemp() do _, io
            redirect_stdout(() -> describe(selected; digits = 2), io)
            seekstart(io)
            @test read(io, String) ==
                  sprint(buffer -> describe(buffer, numeric; digits = 2))
        end

        corner = StatsPlots.cornerplot(selected)
        @test !isempty(corner.series_list)
        @test StatsPlots.cornerplot!(corner, selected) === corner
        @test StatsPlots.cornerplot!(selected) === corner
    else
        @test !isdefined(MCMCChains, :SamplingOutputChains)
    end
end
