using MCMCChains, Tables, Test
using Statistics: std
using Random: Xoshiro

@testset "Summarize to DataFrame tests" begin
    val = rand(1000, 8, 4)
    chns = Chains(
        val,
        ["a", "b", "c", "d", "e", "f", "g", "h"],
        Dict(:internals => ["c", "d", "e", "f", "g", "h"]),
    )

    parm_df = summarize(chns, sections = [:parameters])

    # check that display of ChainDataFrame does not error
    println("compact display:")
    show(stdout, parm_df)
    println("\nverbose display:")
    show(stdout, "text/plain", parm_df)

    @test 0.48 < parm_df[:a, :mean][1] < 0.52
    @test names(parm_df) ==
          [:parameters, :mean, :std, :mcse, :ess_bulk, :ess_tail, :rhat, :ess_per_sec]

    # Indexing tests
    @test isequal(convert(Array, parm_df[:a, :]), convert(Array, parm_df[:a]))
    @test parm_df[:a, :][:, :parameters] == :a
    @test parm_df[[:a, :b], :][:, :parameters] == [:a, :b]

    all_sections_df = summarize(chns, sections = [:parameters, :internals])
    @test all_sections_df isa ChainDataFrame
    @test all_sections_df[:, :parameters] == [:a, :b, :c, :d, :e, :f, :g, :h]
    @test size(all_sections_df) == (8, 8)
    @test all_sections_df.name == ""

    all_sections_dfs = summarize(
        chns,
        sections = [:parameters, :internals],
        name = "Summary",
        append_chains = false,
    )
    @test all_sections_dfs isa Vector{<:ChainDataFrame}
    for (i, all_sections_df) in enumerate(all_sections_dfs)
        @test all_sections_df[:, :parameters] == [:a, :b, :c, :d, :e, :f, :g, :h]
        @test size(all_sections_df) == (8, 8)
        @test all_sections_df.name == "Summary (Chain $i)"
    end

    two_parms_two_funs_df = summarize(chns[[:a, :b]], mean, std)
    @test two_parms_two_funs_df[:, :parameters] == [:a, :b]
    @test size(two_parms_two_funs_df) == (2, 3)

    three_parms_df =
        summarize(chns[[:a, :b, :c]], mean, std, sections = [:parameters, :internals])
    @test three_parms_df[:, :parameters] == [:a, :b, :c]
    @test size(three_parms_df) == (3, 3)

    three_parms_df_2 = summarize(
        chns[[:a, :b, :g]],
        mean,
        std,
        sections = [:parameters, :internals],
        func_names = [:mean, :sd],
    )
    @test three_parms_df_2[:, :parameters] == [:a, :b, :g]
    @test size(three_parms_df_2) == (3, 3)
end

@testset "per-chain summary diagnostics" begin
    rng = Xoshiro(42)
    c1 = Chains(randn(rng, 128), [:a]; info = (start_time = 0.0, stop_time = 1.0))
    c2 = Chains(cumsum(randn(rng, 128)), [:a]; info = (start_time = 1.0, stop_time = 4.0))
    selected = chainscat(c1, c2)[:, :, [2, 1]]
    summaries = summarystats(selected; append_chains = false)
    @test isequal(map(s -> s.nt, summaries), [summarystats(c2).nt, summarystats(c1).nt])

    partly_timed = chainscat(c1, setinfo(c2, (;)))
    timed_summaries = summarystats(partly_timed; append_chains = false)
    @test isequal(
        vec(convert(Array, timed_summaries)[:, end, :]),
        [summaries[2][:a, :ess_per_sec], missing],
    )
end

@testset "summary array conversion" begin
    chn = Chains(reshape(1:12, 3, 2, 2), ["x[2]", "x[1]"])
    summary = mean(group(chn, :x))
    expected = [5.0, 8.0]
    @test summary.nt.parameters == [Symbol("x[2]"), Symbol("x[1]")]
    @test Array(summary) == expected
    @test Array(summary) == Tables.getcolumn(summary, :mean)
    @test Array(mean(sort(group(chn, :x)))) == reverse(expected)
    @test Array{Float32}(summary) == Float32.(expected)
    @test convert(Array, summary) == reshape(expected, 2, 1)
    @test eltype(convert(Array, summary)) === Float64
    single = mean(group(chn, Symbol("x[2]")))
    @test Array(single) == [5.0]
    @test size(convert(Array, single)) == (1, 1)
    @test size(Array(summarize(group(chn, Symbol("x[2]")), mean, std))) == (1, 2)
    multi = summarize(chn, mean, std)
    @test size(Array(multi)) == (2, 2)
    @test Array(multi)[:, 1] == Tables.getcolumn(multi, :mean)
    @test size(Array(ChainDataFrame((parameters = [:a, :b],)))) == (2, 0)
    per_chain = mean(chn; append_chains = false)
    @test convert(Array, per_chain) == reshape([2.0, 5.0, 8.0, 11.0], 2, 1, 2)
    for nt in (
        (parameters = [:a, :b], mean = Float32[1, 2], count = [3, 4]),
        (parameters = [:a, :b], mean = Union{Missing,Float64}[1, missing]),
        (parameters = Symbol[], mean = Float64[]),
    )
        df = ChainDataFrame(nt)
        expected = hcat(values(Base.tail(nt))...)
        expected = size(expected, 2) == 1 ? vec(expected) : expected
        @test isequal(Array(df), expected)
        @test eltype(Array(df)) === eltype(expected)
    end
end
