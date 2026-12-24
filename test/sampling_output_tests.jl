import AbstractMCMC
import StatsPlots

@testset "Chains(::SamplingOutput)" begin
    shared = [:a, :b]
    draws = [
        AbstractMCMC.ParamsWithStats(
            (values = [i, 10k], names = shared),
            (lp = -i, step = 0.1),
        ) for i = 1:4, k = 1:2
    ]
    stats = [AbstractMCMC.SamplingStats(1.0, 2.0, 1.0), missing]
    so = AbstractMCMC.SamplingOutput(
        draws;
        sampling_stats = stats,
        sampler_states = [:s1, :s2],
    )
    chn = Chains(so)
    @test isequal(AbstractMCMC.from_samples(Chains, so).value, chn.value)
    converted = @test_deprecated r"from_samples" convert(Chains, so)
    @test isequal(
        (range(converted), converted.info, converted.value),
        (range(chn), chn.info, chn.value),
    )
    tagged = Chains2(so)
    @test tagged isa Chains2
    @test Chains2(tagged) === tagged
    @test eltype(chn.value) === Float64
    @test chn.value.data[:, :, 2] == [1:4 fill(20, 4) -(1:4) fill(0.1, 4)]
    @test isequal(
        chn.info,
        (
            start_time = [1.0, missing],
            stop_time = [2.0, missing],
            samplerstate = [:s1, :s2],
        ),
    )

    flat = [
        AbstractMCMC.ParamsWithStats(
            (values = [1.0], names = [:a]),
            (lp = -1, acc = missing),
        ),
        AbstractMCMC.ParamsWithStats(
            (values = [2.0], names = [:b]),
            (values = [0.5], names = [:acc]),
        ),
    ]
    c = Chains(AbstractMCMC.SamplingOutput(reshape(flat, 2, 1); sampler_states = [:s]))
    @test names(c) == [:a, :b, :lp, :acc]
    @test isequal(
        c.value.data[:, :, 1],
        [1.0 missing -1.0 missing; missing 2.0 missing 0.5],
    )
    @test c.info == (samplerstate = :s,)

    # A name shared by parameters and statistics, repeated, or without a value.
    for (values, names) in (([1.0], [:lp]), ([1.0, 2.0], [:a, :a]), ([1.0, 2.0], [:a]))
        draw = AbstractMCMC.ParamsWithStats((; values, names), (lp = -1.0,))
        @test_throws ArgumentError Chains(AbstractMCMC.SamplingOutput(fill(draw, 1, 1)))
    end

    nt = [(a = (i, k) == (2, 1) ? missing : 1.0i, b = [i, -k]) for i = 1:3, k = 1:2]
    c = Chains(AbstractMCMC.SamplingOutput(nt))
    output =
        AbstractMCMC.SamplingOutput(nt; iterations = 4:2:8, sampler_states = [:s1, :s2])
    converted = AbstractMCMC.from_samples(Chains, output)
    expected = Chains(output)
    @test isequal(
        (range(converted), converted.info, converted.value),
        (range(expected), expected.info, expected.value),
    )
    @test names(c) == [:a, Symbol("b[1]"), Symbol("b[2]")]
    @test eltype(c.value) === Union{Missing,Float64}
    @test isequal(c.value.data[:, :, 1], [1 1 -1; missing 2 -1; 3 3 -1])
end

@testset "MCMCChains-tagged SamplingOutput" begin
    draws = [
        AbstractMCMC.ParamsWithStats((values = [i + k, -i], names = [:a, :b]), (lp = -i,)) for i = 1:20, k = 1:2
    ]
    tagged = AbstractMCMC.SamplingOutput(draws; tag = MCMCChains.MCMCChainsTag)
    chn = Chains(tagged)
    for f in (summarystats, mean, hpd, ess, rhat, mcse)
        @test isequal(f(tagged).nt, f(chn).nt)
    end
    @test isequal(quantile(tagged; q = [0.5]).nt, quantile(chn; q = [0.5]).nt)
    @test names(tagged, :internals) == [:lp]
    @test describe(tagged) === nothing
    @test mean(tagged, :a) == mean(chn, :a)
    @test isequal(mean(tagged, [:a]).nt, mean(chn, [:a]).nt)
    @test length(StatsPlots.plot(tagged, :a).series_list) ==
          length(StatsPlots.plot(chn, :a).series_list)
    @test sprint(show, Chains2) == "Chains2"
    corner = StatsPlots.cornerplot(tagged)
    @test !isempty(corner.series_list)
    @test StatsPlots.cornerplot!(corner, tagged) === corner
    @test StatsPlots.cornerplot!(tagged) === corner
    ambiguous = Test.detect_ambiguities(MCMCChains; recursive = true)
    @test !any(a -> any(m -> endswith(string(m.file), "sampling_output.jl"), a), ambiguous)
end
