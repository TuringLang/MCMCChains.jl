using AbstractMCMC: SamplingOutput

"""
    SamplingOutputChains(output::AbstractMCMC.SamplingOutput)

Wrap structured draws from a sampling run. The `output` field holds the supplied
`SamplingOutput` and its sampler metadata, and can be passed to methods that accept
`SamplingOutput`. Available with AbstractMCMC 5.18 or later.

Index by draw and chain position. Two integer indices return a draw. A selection of draws
or chains wraps a view of the samples, and `range` returns their original iteration numbers.
Saved sampler states still refer to the end of each original run.
Use `AbstractMCMC.chainscat` to combine chains with matching iteration numbers.

Use `summarystats`, `describe` and `quantile` to summarize draws, or use `plot` and
`cornerplot` with StatsPlots. These operations build a numeric `Chains` from the draws
using `Chains(chain)`. Named tuple draws support real values, missing values and
fixed-length vectors of them. Other draw types use their conversion to `Chains`.

```jldoctest
julia> using AbstractMCMC: SamplingOutput

julia> output = SamplingOutput(reshape([(x = i,) for i in 1:3], 3, 1); iterations = 2:2:6);

julia> chain = SamplingOutputChains(output);

julia> chain[2, 1]
(x = 2,)

julia> range(chain[1:2:3, :])
2:4:6
```
"""
struct SamplingOutputChains{O<:SamplingOutput} <: AbstractMCMC.AbstractChains
    output::O
end

Base.size(chain::SamplingOutputChains, args...) = size(chain.output, args...)
Base.firstindex(chain::SamplingOutputChains, dim::Integer) = firstindex(chain.output, dim)
Base.lastindex(chain::SamplingOutputChains, dim::Integer) = lastindex(chain.output, dim)
Base.range(chain::SamplingOutputChains) = chain.output.iterations

Base.getindex(chain::SamplingOutputChains, draw::Integer, run::Integer) =
    chain.output[draw, run]

function Base.getindex(
    chain::SamplingOutputChains,
    draws::Union{Colon,Integer,AbstractVector{<:Integer}},
    runs::Union{Colon,Integer,AbstractVector{<:Integer}},
)
    return SamplingOutputChains(chain.output[draws, runs])
end

function AbstractMCMC.chainscat(
    chain::SamplingOutputChains,
    chains::SamplingOutputChains...,
)
    outputs = map(c -> c.output, chains)
    return SamplingOutputChains(AbstractMCMC.chainscat(chain.output, outputs...))
end

AbstractMCMC.chainsstack(chains::AbstractVector{<:SamplingOutputChains}) =
    AbstractMCMC.chainscat(chains...)

function Base.show(io::IO, ::MIME"text/plain", chain::SamplingOutputChains)
    niter, nchains = size(chain)
    println(io, "SamplingOutputChains ($niter draws per chain, $nchains chains)")
    print(io, "Iterations: ")
    show(IOContext(io, :limit => true), range(chain))
    print(io, "\nUse `describe(chain)` for summary statistics and quantiles.")
    return nothing
end

function Chains(chain::SamplingOutputChains)
    isempty(chain.output.samples) && throw(ArgumentError("the chain has no draws"))
    return _numeric_chain(chain.output)
end

_numeric_chain(output::SamplingOutput) = convert(Chains, output)

function _numeric_chain(output::SamplingOutput{<:NamedTuple})
    niter, nchains = size(output)
    stats = output.sampling_stats
    info = (;
        start_time = map(s -> ismissing(s) ? missing : s.start, stats),
        stop_time = map(s -> ismissing(s) ? missing : s.stop, stats),
    )
    empty_chain = Chains(
        Array{Union{}}(undef, niter, 0, nchains),
        Symbol[];
        iterations = Int.(output.iterations),
        info,
    )
    return hcat(empty_chain, output.samples)
end

summarystats(chain::SamplingOutputChains; kwargs...) =
    summarystats(Chains(chain); kwargs...)
quantile(chain::SamplingOutputChains; kwargs...) = quantile(Chains(chain); kwargs...)
DataAPI.describe(io::IO, chain::SamplingOutputChains; kwargs...) =
    DataAPI.describe(io, Chains(chain); kwargs...)
DataAPI.describe(chain::SamplingOutputChains; kwargs...) =
    DataAPI.describe(stdout, chain; kwargs...)

@recipe f(chain::SamplingOutputChains, parameters = Int[]) = Chains(chain), parameters
