using AbstractMCMC: ParamsWithStats, SamplingOutput

function AbstractMCMC.from_samples(
    ::Type{Chains},
    samples::AbstractMatrix{<:ParamsWithStats{<:NamedTuple{(:values, :names)}}},
)
    param_names, params = _flat_columns(map(s -> s.params, samples))
    stat_names, stats = _flat_columns(map(s -> _flat(s.stats), samples))
    clash = intersect(param_names, stat_names)
    isempty(clash) ||
        throw(ArgumentError("names $clash are both parameters and statistics"))
    return Chains(
        cat(params, stats; dims = 2),
        vcat(param_names, stat_names),
        (internals = stat_names,),
    )
end

_flat(stats::NamedTuple{(:values, :names)}) = stats
_flat(stats::NamedTuple) = (
    values = collect(promote_type(map(typeof, values(stats))...), values(stats)),
    names = keys(stats),
)

# Columns are the union of names in first-seen order; a draw lacking a name holds `missing`.
function _flat_columns(draws::AbstractMatrix)
    names = unique(Symbol[name for draw in draws for name in draw.names])
    T = mapreduce(draw -> eltype(draw.values), promote_type, draws; init = Union{})
    complete = all(draw -> length(draw.names) == length(names), draws)
    dims = (size(draws, 1), length(names), size(draws, 2))
    data = complete ? Array{T}(undef, dims) : Array{Union{Missing,T}}(missing, dims)
    column = Dict(zip(names, eachindex(names)))
    _fill_columns!(data, draws, column)
    return names, data
end

function _fill_columns!(data, draws, column)
    checked = nothing
    for k in axes(draws, 2), i in axes(draws, 1)
        draw = draws[i, k]
        length(draw.names) == length(draw.values) ||
            throw(ArgumentError("a draw needs one name per value"))
        draw.names === checked ||
            allunique(draw.names) ||
            throw(ArgumentError("names $(draw.names) are not unique"))
        checked = draw.names
        for (name, value) in zip(draw.names, draw.values)
            data[i, column[name], k] = value
        end
    end
end

"""
    Chains(output::AbstractMCMC.SamplingOutput)

Copy the draws of a sampling run into a `Chains`. Each draw must be, or convert to,
AbstractMCMC's flat form `ParamsWithStats{<:NamedTuple{(:values, :names)}}`. Parameters form
the `:parameters` section and statistics the `:internals` section, and extras are dropped; a
draw lacking a name holds `missing` in its column, and a name that is both a parameter and a
statistic throws an `ArgumentError`. A draw may instead be a `NamedTuple` of real or
`missing` values and vectors of them, read as `hcat(chain, draws)` reads it: every draw has
the same names and vector lengths, all are parameters, and an entry `x` holding a vector
gives the columns `x[1]`, `x[2]`, and so on. `range` returns the iteration numbers of
`output`, and `info` holds `start_time`, `stop_time` and `samplerstate` when recorded, one
per chain or a single value for one chain.

The result keeps no link back to `output`, so keep `output` for anything that needs the
structured draws. `AbstractMCMC.from_samples(Chains, output)` does the same.

```jldoctest
julia> using AbstractMCMC: ParamsWithStats, SamplingOutput

julia> draws = [ParamsWithStats((values = [0.5i], names = [:x]), (lp = -i,)) for i in 1:3, _ in 1:1];

julia> chn = Chains(SamplingOutput(draws; iterations = 2:2:6));

julia> names(chn, :internals)
1-element Vector{Symbol}:
 :lp

julia> range(chn)
2:2:6
```
"""
function Chains(output::SamplingOutput)
    chn = if output isa SamplingOutput{<:NamedTuple}
        # The empty chain's `Union{}` element type promotes to that of the draws.
        blank = Chains(Array{Union{}}(undef, size(output, 1), 0, size(output, 2)), Symbol[])
        hcat(blank, output.samples)
    else
        T = ParamsWithStats{<:NamedTuple{(:values, :names)}}
        AbstractMCMC.from_samples(Chains, AbstractMCMC.to_samples(T, output))
    end
    starts = map(s -> ismissing(s) ? missing : s.start, output.sampling_stats)
    stops = map(s -> ismissing(s) ? missing : s.stop, output.sampling_stats)
    info = (;)
    for (key, values) in
        ((:start_time, starts), (:stop_time, stops), (:samplerstate, output.sampler_states))
        any(!ismissing, values) || continue
        value = size(output, 2) == 1 ? only(values) : values
        info = merge(info, NamedTuple{(key,)}((value,)))
    end
    return setinfo(setrange(chn, convert(AbstractVector{Int}, output.iterations)), info)
end

AbstractMCMC.from_samples(::Type{Chains}, output::SamplingOutput) = Chains(output)

struct MCMCChainsTag end

"""
    Chains2

The type of an `AbstractMCMC.SamplingOutput` that MCMCChains summarises and plots, including
with `StatsPlots.cornerplot`, through [`Chains`](@ref), converting it on each call.
`sample(...; chain_type = Chains2)` returns one; `Chains2(output)` tags an existing
`SamplingOutput`.

```jldoctest
julia> using AbstractMCMC: AbstractMCMC, ParamsWithStats

julia> draws = [ParamsWithStats((values = [float(i)], names = [:x]), (;)) for i in 1:4, _ in 1:2];

julia> output = AbstractMCMC.from_samples(Chains2, draws);

julia> output isa Chains2
true

julia> mean(output)[:x, :mean]
2.5
```
"""
const Chains2 = SamplingOutput{
    T,
    I,
    S,
    L,
    A,
    MCMCChainsTag,
} where {
    T,
    I<:AbstractVector{<:Integer},
    S<:Union{AbstractMCMC.SamplingStats,Missing},
    L,
    A<:AbstractMatrix{T},
}
Chains2(output::SamplingOutput) = AbstractMCMC.from_samples(Chains2, output)

# Base prints an alias only when it binds every type variable; `Chains2` binds only the tag.
Base.show(io::IO, ::Type{Chains2}) = print(io, "Chains2")

for f in (
    :summarystats,
    :quantile,
    :mean,
    :hpd,
    :(MCMCDiagnosticTools.ess),
    :(MCMCDiagnosticTools.rhat),
    :(MCMCDiagnosticTools.mcse),
)
    @eval $f(output::Chains2; kw...) = $f(Chains(output); kw...)
end
mean(output::Chains2, syms::Union{Symbol,AbstractString}) = mean(Chains(output), syms)
mean(output::Chains2, syms::AbstractVector) = mean(Chains(output), syms)
Base.names(output::Chains2, args...) = names(Chains(output), args...)
DataAPI.describe(io::IO, output::Chains2; kw...) = describe(io, Chains(output); kw...)
DataAPI.describe(output::Chains2; kw...) = describe(stdout, output; kw...)
@recipe f(output::Chains2, args...) = (Chains(output), args...)
