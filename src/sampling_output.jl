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
