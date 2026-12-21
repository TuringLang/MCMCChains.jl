#################### Chains ####################

## Constructors ##

# Constructor to handle a vector of vectors.
Chains(val::AbstractVector{<:AbstractVector{<:Union{Missing,Real}}}, args...; kwargs...) =
    Chains(copy(reduce(hcat, val)'), args...; kwargs...)

# Constructor to handle a 1D array.
Chains(val::AbstractVector{<:Union{Missing,Real}}, args...; kwargs...) =
    Chains(reshape(val, :, 1, 1), args...; kwargs...)

# Constructor to handle a 2D array
Chains(val::AbstractMatrix{<:Union{Missing,Real}}, args...; kwargs...) =
    Chains(reshape(val, size(val, 1), size(val, 2), 1), args...; kwargs...)

# Constructor to handle parameter names that are not Symbols.
function Chains(
    val::AbstractArray{<:Union{Missing,Real},3},
    parameter_names::AbstractVector,
    args...;
    kwargs...,
)
    return Chains(val, Symbol.(parameter_names), args...; kwargs...)
end

# Generic chain constructor.
function Chains(
    val::AbstractArray{<:Union{Missing,Real},3},
    parameter_names::AbstractVector{Symbol} = Symbol.(:param_, 1:size(val, 2)),
    name_map = (parameters = parameter_names,);
    start::Int = 1,
    thin::Int = 1,
    iterations::AbstractVector{Int} = range(start; step = thin, length = size(val, 1)),
    evidence = missing,
    info::NamedTuple = NamedTuple(),
)
    # Check that iteration numbers are reasonable
    if length(iterations) != size(val, 1)
        error(
            "length of `iterations` (",
            length(iterations),
            ") is not equal to the number of iterations (",
            size(val, 1),
            ")",
        )
    end
    if !isempty(iterations) && first(iterations) < 1
        error("iteration numbers must be positive integers")
    end
    if !isstrictlyincreasing(iterations)
        error("iteration numbers must be strictly increasing")
    end

    # Make sure that we have a `:parameters` index and # Copying can avoid state mutation.
    _name_map = initnamemap(name_map)

    # Preclean the name_map of names that aren't in the
    # parameter_names vector.
    for names in _name_map
        filter!(x -> x ∈ parameter_names, names)
    end

    # Store unassigned variables.
    unassigned = OrderedCollections.OrderedSet{Symbol}()

    # Check that all parameters are assigned.
    for param in parameter_names
        if all(param ∉ names for names in _name_map)
            push!(unassigned, param)
        end
    end

    # Assign all unassigned parameter names.
    append!(_name_map[:parameters], unassigned)

    # Construct the AxisArray.
    arr = AxisArray(val; iter = iterations, var = parameter_names, chain = 1:size(val, 3))

    # Create the new chain.
    return Chains(arr, evidence, _name_map, info)
end

"""
    Chains(c::Chains, section::Union{Symbol,AbstractString})
    Chains(c::Chains, sections)

Return a new chain with only a specific `section` or multiple `sections` pulled out.

# Examples
```jldoctest
julia> chn = Chains(rand(100, 2, 1), [:a, :b], Dict(:internals => [:a]));

julia> names(chn)
2-element Vector{Symbol}:
 :a
 :b

julia> chn2 = Chains(chn, :internals);

julia> names(chn2)
1-element Vector{Symbol}:
 :a
```
"""
Chains(c::Chains, section::Union{Symbol,AbstractString}) = Chains(c, (section,))
function Chains(chn::Chains, sections)
    # Make sure the sections exist first.
    all(haskey(chn.name_map, Symbol(x)) for x in sections) ||
        error("some sections are not present in the chain")

    # Create the new section map.
    name_map = (; (Symbol(k) => chn.name_map[Symbol(k)] for k in sections)...)

    # Extract wanted values.
    value = chn.value[:, reduce(vcat, name_map), :]

    # Create the new chain.
    return Chains(value, chn.logevidence, name_map, chn.info)
end
Chains(chain::Chains, ::Nothing) = chain

# Groups of parameters

"""
    namesingroup(chains::Chains, sym::Union{AbstractString,Symbol}; index_type::Symbol=:bracket)

Return the parameters with the same name `sym`, but have a different index. Bracket indexing format
in the form of `:sym[index]` is assumed by default. Use `index_type=:dot` for parameters with dot 
indexing, i.e. `:sym.index`.

If the chain contains a parameter of name `:sym` it will be returned as well.

# Example
```jldoctest
julia> chn = Chains(rand(100, 2, 2), ["A[1]", "A[2]"]);

julia> namesingroup(chn, :A)
2-element Vector{Symbol}:
 Symbol("A[1]")
 Symbol("A[2]")

julia> # Also works for specific elements.
       namesingroup(chn, Symbol("A[1]"))
1-element Vector{Symbol}:
 Symbol("A[1]")

```
```jldoctest
julia> chn = Chains(rand(100, 3, 2), ["A.1", "A.2", "B"]);

julia> namesingroup(chn, :A; index_type=:dot)
2-element Vector{Symbol}:
 Symbol("A.1")
 Symbol("A.2")
```
"""
namesingroup(chains::Chains, sym::AbstractString; kwargs...) =
    namesingroup(chains, Symbol(sym); kwargs...)
function namesingroup(chains::Chains, sym::Symbol; index_type::Symbol = :bracket)
    if index_type !== :bracket && index_type !== :dot
        error("index_type must be :bracket or :dot")
    end
    idx_str = index_type == :bracket ? "[" : "."
    # Start by looking up the symbols in the list of parameter names.
    names_of_params = names(chains)
    regex = Regex("^\\Q$sym\\E\$|^\\Q$sym$idx_str\\E")
    indices = findall(x -> match(regex, string(x)) !== nothing, names(chains))
    return names_of_params[indices]
end

"""
    group(chains::Chains, name::Union{AbstractString,Symbol}; index_type::Symbol=:bracket)

Return a subset of the chain containing parameters with the same `name`, but a different index.

Bracket indexing format in the form of `:name[index]` is assumed by default. Use `index_type=:dot` for parameters with dot 
indexing, i.e. `:sym.index`.
"""
function group(chains::Chains, name::Union{AbstractString,Symbol}; kwargs...)
    return chains[:, namesingroup(chains, name; kwargs...), :]
end

#################### Indexing ####################

Base.getindex(c::Chains, i::Integer) = c[i, :, :]
Base.getindex(c::Chains, i::AbstractVector{<:Integer}) = c[i, :, :]

Base.getindex(c::Chains, v::AbstractString) = c[:, Symbol(v), :]
Base.getindex(c::Chains, v::AbstractVector{<:AbstractString}) = c[:, Symbol.(v), :]

Base.getindex(c::Chains, v::Symbol) = c[:, v, :]
Base.getindex(c::Chains, v::AbstractVector{Symbol}) = c[:, v, :]

Base.getindex(chn::Chains, i, j, k) = _getindex(chn, chn.value[_toindex(i, j, k)...])
Base.getindex(chn::Chains, i, j::AbstractVector{<:AbstractString}, k) =
    chn[i, Symbol.(j), k]
function Base.getindex(chn::Chains, i, j::AbstractVector{Symbol}, k)
    indices = _parameter_indices(chn, j)
    return _getindex(chn, chn.value[_toindex(i, indices, k)...])
end

function _parameter_indices(chn::Chains, requested::AbstractVector{Symbol})
    available = Dict{Symbol,Int}()
    for (index, name) in enumerate(names(chn))
        get!(available, name, index)
    end
    return map(requested) do name
        haskey(available, name) || throw(ArgumentError("index $name not found"))
        return available[name]
    end
end

_getindex(::Chains, data) = data
function _getindex(chains::Chains, data::AxisArray{<:Any,3})
    names = data.axes[2].val
    namemap = namemap_intersect(chains.name_map, names)
    return Chains(data, chains.logevidence, namemap, chains.info)
end

# convert strings to symbols but try to keep all dimensions for multiple parameters
_toindex(i, j, k) = (i, string2symbol(j), k)
_toindex(i::Integer, j, k) = (i:i, string2symbol(j), k)
_toindex(i, j, k::Integer) = (i, string2symbol(j), k:k)
_toindex(i::Integer, j, k::Integer) = (i:i, string2symbol(j), k:k)

# return an array or a number if a single parameter is specified
const SingleIndex = Union{Symbol,AbstractString,Integer}
_toindex(i, j::SingleIndex, k) = (i, string2symbol(j), k)
_toindex(i::Integer, j::SingleIndex, k) = (i, string2symbol(j), k)
_toindex(i, j::SingleIndex, k::Integer) = (i, string2symbol(j), k)
_toindex(i::Integer, j::SingleIndex, k::Integer) = (i, string2symbol(j), k)

Base.setindex!(c::Chains, v, i...) = setindex!(c.value, v, i...)
Base.setindex!(c::Chains, v, j::AbstractVector{Symbol}) = setindex!(c, v, :, j, :)
Base.setindex!(c::Chains, v, j::AbstractVector{<:AbstractString}) =
    setindex!(c, v, :, Symbol.(j), :)
Base.setindex!(c::Chains, v, i, j::AbstractVector{<:AbstractString}, k) =
    setindex!(c, v, i, Symbol.(j), k)
function Base.setindex!(c::Chains, v, i, j::AbstractVector{Symbol}, k)
    return setindex!(c.value, v, _toindex(i, _parameter_indices(c, j), k)...)
end
Base.lastindex(c::Chains) = lastindex(c.value, 1)
Base.lastindex(c::Chains, d::Integer) = lastindex(c.value, d)

function Base.hcat(c::Chains, addition::Pair, additions::Pair...)
    added_names = Symbol[]
    added_data = []
    for (key, values) in (addition, additions...)
        key isa Union{Symbol,AbstractString} ||
            throw(ArgumentError("parameter names must be symbols or strings"))
        _check_addition_axes(c, values)
        name = Symbol(key)
        parameter_names, data = _addition_data(name, values, size(c, 1), size(c, 3))
        append!(added_names, parameter_names)
        push!(added_data, data)
    end
    all_names = vcat(names(c), added_names)
    length(unique(all_names)) == length(all_names) ||
        throw(ArgumentError("non-unique parameter names"))

    data = cat(c.value.data, added_data...; dims = 2)
    value = AxisArray(data; iter = range(c), var = all_names, chain = chains(c))
    name_map = merge_union(c.name_map, (parameters = added_names,))
    return Chains(value, c.logevidence, name_map, c.info)
end

function Base.hcat(c::Chains, draws::AbstractMatrix)
    size(draws) == (size(c, 1), size(c, 3)) ||
        throw(DimensionMismatch("generated values must match the iterations and chains"))
    _check_addition_axes(c, draws)
    isempty(draws) && throw(ArgumentError("cannot infer names from empty generated values"))
    (eltype(draws) <: NamedTuple || all(x -> x isa NamedTuple, draws)) ||
        throw(ArgumentError("generated values must be named tuples"))
    keys = propertynames(first(draws))
    isempty(keys) && throw(ArgumentError("generated values must have at least one name"))
    all(
        x ->
            length(propertynames(x)) == length(keys) &&
                all(key -> hasproperty(x, key), keys),
        draws,
    ) || throw(ArgumentError("generated values must have the same names"))
    return hcat(c, (key => getproperty.(draws, key) for key in keys)...)
end

_check_addition_axes(::Chains, ::Any) = nothing

function _check_addition_axes(c::Chains, values::AxisArray)
    ndims(values) in (2, 3) || return nothing
    axis_names = AxisArrays.axisnames(values)
    (first(axis_names), last(axis_names)) == (:iter, :chain) ||
        throw(ArgumentError("added AxisArray must have :iter and :chain axes"))
    axis_values = AxisArrays.axisvalues(values)
    first(axis_values) == range(c) || throw(ArgumentError("chain ranges differ"))
    last(axis_values) == chains(c) || throw(ArgumentError("sets of chains differ"))
    return nothing
end

function _addition_data(name::Symbol, values, niter::Int, nchains::Int)
    values isa AbstractArray || throw(ArgumentError("parameter values must be an array"))
    if ndims(values) == 2
        size(values) == (niter, nchains) || throw(
            DimensionMismatch("parameter values must match the iterations and chains"),
        )
        if eltype(values) <: Union{Missing,Real}
            return [name], reshape(values, niter, 1, nchains)
        end
        isempty(values) && throw(ArgumentError("cannot infer the length of empty vectors"))
        first(values) isa AbstractVector ||
            throw(ArgumentError("parameter values must be real or vectors of real values"))
        nparams = length(first(values))
        nparams > 0 || throw(ArgumentError("parameter vectors must not be empty"))
        all(
            x -> x isa AbstractVector{<:Union{Missing,Real}} && length(x) == nparams,
            values,
        ) ||
            throw(ArgumentError("parameter vectors must have equal length and real values"))
        parameter_names = [Symbol("$name[$i]") for i = 1:nparams]
        data = cat(
            (reshape(getindex.(values, i), niter, 1, nchains) for i = 1:nparams)...;
            dims = 2,
        )
        eltype(data) <: Union{Missing,Real} ||
            throw(ArgumentError("parameter values must be real or missing"))
        return parameter_names, data
    elseif ndims(values) == 3
        size(values, 1) == niter && size(values, 3) == nchains || throw(
            DimensionMismatch("parameter values must match the iterations and chains"),
        )
        nparams = size(values, 2)
        nparams > 0 ||
            throw(ArgumentError("parameter arrays must have a parameter dimension"))
        eltype(values) <: Union{Missing,Real} ||
            throw(ArgumentError("parameter values must be real or missing"))
        return [Symbol("$name[$i]") for i = 1:nparams], values
    end
    throw(ArgumentError("parameter values must have two or three dimensions"))
end

function _ordered_group_names(c::Chains, v::Symbol)
    syms = namesingroup(c, v)
    isempty(syms) && return syms
    pattern = Regex("^\\Q$v\\E\\[([0-9]+(?:,\\s*[0-9]+)*)\\]\$")
    indices = map(syms) do name
        m = match(pattern, string(name))
        isnothing(m) && return nothing
        parts = tryparse.(Int, strip.(split(m.captures[1], ',')))
        any(isnothing, parts) && return nothing
        return Tuple(something.(parts))
    end
    isnothing(first(indices)) && return syms
    rank = length(first(indices))
    all(index -> !isnothing(index) && length(index) == rank, indices) || return syms
    return syms[sortperm(indices; by = reverse)]
end

function _flattened_parameter(c::Chains, name::Symbol)
    draws = c.value[:, name, :]
    return length(draws) == 1 ? only(draws) : draws
end

"""
    Base.get(c::Chains, v::Symbol; flatten=false)
    Base.get(c::Chains, vs::Vector{Symbol}; flatten=false)

Return a `NamedTuple` with `v` as the key, and matching parameter
names as the values.
When all names have the same number of numeric indices, they follow Julia's array order.

Passing `flatten=true` will return a `NamedTuple` with keys ungrouped.
A one-draw, one-chain selection has scalar flattened values.

# Example

```jldoctest
julia> chn = Chains([1:2 3:4]);

julia> get(chn, :param_1)
(param_1 = [1; 2;;],)

julia> get(chn, [:param_2])
(param_2 = [3; 4;;],)

julia> get(chn, :param_1; flatten=true)
(param_1 = [1; 2;;],)
```
"""
function Base.get(c::Chains, vs::Vector{Symbol}; flatten = false)
    pairs = OrderedCollections.OrderedDict()
    for v in vs
        syms = _ordered_group_names(c, v)
        if flatten
            for name in syms
                pairs[name] = _flattened_parameter(c, name)
            end
        elseif length(syms) > 1
            pairs[v] = ntuple(i -> c.value[:, syms[i], :], length(syms))
        elseif !isempty(syms)
            pairs[v] = c.value[:, only(syms), :]
        end
    end
    return _dict2namedtuple(pairs)
end
Base.get(c::Chains, v::Symbol; flatten = false) = get(c, [v]; flatten = flatten)

"""
    get(c::Chains; section::Union{Symbol,AbstractVector{Symbol}}, flatten=false)

Return all parameters in a given section(s) as a `NamedTuple`.

Passing `flatten=true` will return a `NamedTuple` with keys ungrouped.
A one-draw, one-chain selection has scalar flattened values.

# Example

```jldoctest
julia> chn = Chains([1:2 3:4], [:a, :b], Dict(:internals => [:a]));

julia> get(chn; section=:parameters)
(b = [3; 4;;],)

julia> get(chn; section=[:internals])
(a = [1; 2;;],)
```
"""
function Base.get(c::Chains; section::Union{Symbol,AbstractVector{Symbol}}, flatten = false)
    names = OrderedCollections.OrderedSet(Symbol[])
    regex = r"[^\[]*"
    _section = section isa Symbol ? (section,) : section
    for v in _section
        v in keys(c.name_map) || error("section $v does not exist")

        # If the name contains a bracket,
        # split it so get can group them correctly.
        if flatten
            union!(names, c.name_map[v])
        else
            for name in c.name_map[v]
                m = match(regex, string(name))
                push!(names, Symbol(m.match))
            end
        end
    end

    if flatten
        pairs = OrderedCollections.OrderedDict()
        for name in names
            pairs[name] = _flattened_parameter(c, name)
        end
        return _dict2namedtuple(pairs)
    end
    return get(c, collect(names))
end

"""
    get_params(c::Chains; flatten=false)

Return all parameters packaged as a `NamedTuple`. Variables with a bracket
in their name (as in "P[1]") will be grouped into the returned value as P.

Passing `flatten=true` will return a `NamedTuple` with keys ungrouped.

# Example

```jldoctest
julia> chn = Chains(1:5);

julia> x = get_params(chn);

julia> x.param_1
2-dimensional AxisArray{Int64,2,...} with axes:
    :iter, 1:1:5
    :chain, 1:1
And data, a 5×1 Matrix{Int64}:
 1
 2
 3
 4
 5
```
"""
get_params(c::Chains; flatten = false) = get(c, section = sections(c), flatten = flatten)

#################### Base Methods ####################

function Base.show(io::IO, chains::Chains)
    print(io, "MCMC chain (", summary(chains.value.data), ")")
end

function Base.show(io::IO, mime::MIME"text/plain", chains::Chains)
    print(io, "Chains ", chains, ":\n\n", header(chains))
    println(io, "\nUse `describe(chains)` for summary statistics and quantiles.")
end

Base.keys(c::Chains) = names(c)
Base.size(c::Chains) = size(c.value)
Base.size(c::Chains, ind) = size(c)[ind]
Base.length(c::Chains) = length(range(c))
Base.first(c::Chains) = first(c.value[Axis{:iter}].val)
Base.step(c::Chains) = step(c.value[Axis{:iter}].val)
Base.last(c::Chains) = last(c.value[Axis{:iter}].val)

Base.convert(::Type{Array}, chn::Chains) = convert(Array, chn.value)

# Convenience functions to handle different types of 
# timestamps.
to_datetime(t::DateTime) = t
to_datetime(t::Float64) = unix2datetime(t)
to_datetime(t) = missing
to_datetime_vec(t::Union{Float64,DateTime}) = [to_datetime(t)]
to_datetime_vec(t::DateTime) = [to_datetime(t)]
to_datetime_vec(ts::Vector) = map(to_datetime, ts)
to_datetime_vec(ts) = [missing]

min_datetime(ts) = minimum(to_datetime_vec(ts))
max_datetime(ts) = maximum(to_datetime_vec(ts))


"""
    min_start(c::Chains)

Retrieve the minimum of the start times (as `DateTime`) from `chain.info`.

It is assumed that the start times are stored in `chain.info.start_time` as
`DateTime` or unix timestamps of type `Float64`.
"""
min_start(c::Chains) = min_datetime(start_times(c))

"""
    max_stop(c::Chains)

Retrieve the maximum of the stop times (as `DateTime`) from `chain.info`.

It is assumed that the start times are stored in `chain.info.stop_time` as
`DateTime` or unix timestamps of type `Float64`.
"""
max_stop(c::Chains) = max_datetime(stop_times(c))

"""
    start_times(c::Chains)

Retrieve the contents of `c.info.start_time`, or `missing` if no 
`start_time` is set.
"""
start_times(c::Chains) = to_datetime_vec(get(c.info, :start_time, missing))

"""
    stop_times(c::Chains)

Retrieve the contents of `c.info.stop_time`, or `missing` if no 
`stop_time` is set.
"""
stop_times(c::Chains) = to_datetime_vec(get(c.info, :stop_time, missing))

"""
    wall_duration(c::Chains; start=min_start(c), stop=max_stop(c))

Calculate the wall clock time for all chains in seconds.

The duration is calculated as `stop - start`, where as default `stop`
is the latest stopping time and `start` is the earliest starting time.
"""
function wall_duration(c::Chains; start = min_start(c), stop = max_stop(c))
    # DateTime - DateTime returns a Millisecond value,
    # divide by 1k to get seconds.
    return if start === missing || stop === missing
        return missing
    else
        return Dates.value(stop - start) / 1000
    end
end

"""
    compute_duration(c::Chains; start=start_times(c), stop=stop_times(c))

Calculate the compute time for all chains in seconds.

The duration is calculated as the sum of `start - stop` in seconds. 

`compute_duration` is more useful in cases of parallel sampling, where `wall_duration`
may understate how much computation time was utilitzed.
"""
function compute_duration(c::Chains; start = start_times(c), stop = stop_times(c))
    # Calculate total time for each chain, then add it up.
    if start === missing || stop === missing
        return missing
    else
        calc = sum(stop - start)
        if calc === missing
            return missing
        else
            return Dates.value(calc) / 1000
        end
    end
end

#################### Auxilliary Functions ####################

"""
    range(chains::Chains)

Return the range of iteration indices of the `chains`.
"""
Base.range(chains::Chains) = chains.value[Axis{:iter}].val

"""
    setrange(chains::Chains, range::AbstractVector{Int})

Generate a new chain from `chains` with iterations indexed by `range`.

The new chain and `chains` share the same data in memory.
"""
function setrange(chains::Chains, range::AbstractVector{Int})
    if length(chains) != length(range)
        error(
            "length of `range` (",
            length(range),
            ") is not equal to the number of iterations (",
            length(chains),
            ")",
        )
    end
    if !isempty(range) && first(range) < 1
        error("iteration numbers must be positive integers")
    end
    isstrictlyincreasing(range) || error("iteration numbers must be strictly increasing")

    value = AxisArray(
        chains.value.data;
        iter = range,
        var = names(chains),
        chain = MCMCChains.chains(chains),
    )

    return Chains(value, chains.logevidence, chains.name_map, chains.info)
end

"""
    resetrange(chains::Chains)

Generate a new chain from `chains` with iterations indexed by `1:n`, where `n` is the number
of samples per chain.

The new chain and `chains` share the same data in memory.
"""
resetrange(chains::Chains) = setrange(chains, 1:size(chains, 1))

"""
    chains(c::Chains)

Return the names or symbols of each chain in a `Chains` object.
"""
function chains(c::Chains)
    return c.value[Axis{:chain}].val
end

"""
    names(chains::Chains)

Return the parameter names in the `chains`.
"""
Base.names(chains::Chains) = chains.value[Axis{:var}].val

"""
    names(chains::Chains, section::Symbol)

Return the parameter names of a `section` in the `chains`.
"""
Base.names(chains::Chains, section::Symbol) =
    convert(Vector{Symbol}, chains.name_map[section])

"""
    names(chains::Chains, sections)

Return the parameter names of the `sections` in the `chains`.
"""
function Base.names(c::Chains, sections)
    names = Symbol[]
    for section in sections
        append!(names, c.name_map[section])
    end
    return names
end

"""
    get_sections(chains[, sections])

Return multiple `Chains` objects, each containing only a single section.
"""
function get_sections(chains::Chains, sections = keys(chains.name_map))
    return [Chains(chains, section) for section in sections]
end
get_sections(chains::Chains, section::Union{Symbol,AbstractString}) =
    Chains(chains, section)

"""
    sections(c::Chains)

Retrieve a list of the sections in a chain.
"""
sections(c::Chains) = collect(keys(c.name_map))

"""
    header(c::Chains; section=missing)

Return a string containing summary information for a `Chains` object.
If the `section` keyword is used, this function prints only the relevant section
header.

# Example
```julia
# Printing the whole header.
header(chn)

# Print only one section's header.
header(chn, section = :parameter)
```
"""
function header(c::Chains; section = missing)
    rng = range(c)

    # Function to make section strings.
    section_str(sec, arr) = string(
        "$sec",
        repeat(" ", 18 - length(string(sec))),
        "= $(join(map(string, arr), ", "))\n",
    )

    # Get the timing stats
    wall = wall_duration(c)
    compute = compute_duration(c)

    # Set up string array.
    section_strings = String[]

    # Get section lines.
    if section isa Missing
        for (sec, nms) in pairs(c.name_map)
            section_string = section_str(sec, nms)
            push!(section_strings, section_string)
        end
    else
        section in keys(c.name_map) ||
            throw(ArgumentError("$section not found in name map."))
        section_string = section_str(section, c.name_map[section])
        push!(section_strings, section_string)
    end

    # Return header.
    return string(
        ismissing(c.logevidence) ? "" : "Log evidence      = $(c.logevidence)\n",
        "Iterations        = $(range(c))\n",
        "Number of chains  = $(size(c, 3))\n",
        "Samples per chain = $(length(range(c)))\n",
        ismissing(wall) ? "" : "Wall duration     = $(round(wall, digits=2)) seconds\n",
        ismissing(compute) ? "" :
        "Compute duration  = $(round(compute, digits=2)) seconds\n",
        section_strings...,
    )
end

function indiscretesupport(c::Chains, bounds::Tuple{Real,Real} = (0, Inf))
    nrows, nvars, nchains = size(c.value)
    result = Array{Bool}(undef, nvars * (nrows > 0))
    for i = 1:nvars
        result[i] = true
        for j = 1:nrows, k = 1:nchains
            x = c.value[j, i, k]
            if !isinteger(x) || x < bounds[1] || x > bounds[2]
                result[i] = false
                break
            end
        end
    end
    return result
end

function link(c::Chains)
    cc = copy(c.value.data)
    for j in axes(cc, 2)
        x = cc[:, j, :]
        if minimum(x) > 0.0
            cc[:, j, :] = maximum(x) < 1.0 ? StatsFuns.logit.(x) : log.(x)
        end
    end
    return cc
end

### Chains specific functions ###

"""
    sort(c::Chains[; lt=NaturalSort.natural])

Return a new column-sorted version of `c`.

By default the columns are sorted in natural sort order.
"""
function Base.sort(c::Chains; lt = NaturalSort.natural)
    v = c.value
    x, y, z = size(v)
    unsorted = collect(zip(1:y, v.axes[2].val))
    sorted = sort(unsorted, by = x -> string(x[2]), lt = lt)
    new_axes = (v.axes[1], Axis{:var}([n for (_, n) in sorted]), v.axes[3])
    new_v = copy(v.data)
    for i in eachindex(sorted)
        new_v[:, i, :] = v[:, sorted[i][1], :]
    end

    aa = AxisArray(new_v, new_axes...)

    # Sort the name map too:
    namemap = deepcopy(c.name_map)
    for names in namemap
        sort!(names, by = string, lt = lt)
    end

    return Chains(aa, c.logevidence, namemap, c.info)
end

"""
    setinfo(c::Chains, n::NamedTuple)

Return a new `Chains` object with a `NamedTuple` type `n` placed in the `info` field.

# Example
```julia
new_chn = setinfo(chn, NamedTuple{(:a, :b)}((1, 2)))
```
"""
function setinfo(c::Chains, n::NamedTuple)
    return Chains(c.value, c.logevidence, c.name_map, n)
end

"""
    set_section(chains::Chains, namemap)

Create a new `Chains` object from `chains` with the provided `namemap` mapping of parameter
names.

Both chains share the same underlying data. Any parameters in the chain that are unassigned
will be placed into the `:parameters` section.
"""
function set_section(chains::Chains, namemap)
    # Initialize the name map.
    _namemap = initnamemap(namemap)

    # Make sure all the names are in the new name map.
    newnames = Set(Symbol[])
    names_of_params = names(chains)
    for names in _namemap
        filter!(x -> x ∈ names_of_params, names)
        for name in names
            push!(newnames, name)
        end
    end
    missingnames = setdiff(names_of_params, newnames)

    # Assign everything that is missing to :parameters.
    if !isempty(missingnames)
        @warn "Section mapping does not contain all parameter names, " *
              "$missingnames assigned to :parameters."
        for name in missingnames
            push!(_namemap.parameters, name)
        end
    end

    return Chains(chains.value, chains.logevidence, _namemap, chains.info)
end

_default_sections(c::Chains) = haskey(c.name_map, :parameters) ? :parameters : nothing

function _clean_sections(chains::Chains, sections)
    return filter(sections) do section
        haskey(chains.name_map, Symbol(section))
    end
end
function _clean_sections(chains::Chains, section::Union{AbstractString,Symbol})
    return haskey(chains.name_map, Symbol(section)) ? section : ()
end
_clean_sections(::Chains, ::Nothing) = nothing


#################### Concatenation ####################

Base.cat(c::Chains, cs::Chains...; dims = Val(1)) = _cat(dims, c, cs...)
Base.cat(c::T, cs::T...; dims = Val(1)) where {T<:Chains} = _cat(dims, c, cs...)

Base.vcat(c::Chains, cs::Chains...) = _cat(Val(1), c, cs...)
Base.vcat(c::T, cs::T...) where {T<:Chains} = _cat(Val(1), c, cs...)

Base.hcat(c::Chains, cs::Chains...) = _cat(Val(2), c, cs...)
Base.hcat(c::T, cs::T...) where {T<:Chains} = _cat(Val(2), c, cs...)

AbstractMCMC.chainscat(c::Chains, cs::Chains...) = _cat(Val(3), c, cs...)
AbstractMCMC.chainsstack(c::AbstractVector{<:Chains}) = AbstractMCMC.chainscat(c...)

_cat(dim::Int, cs::Chains...) = _cat(Val(dim), cs...)

# The union of the names in first-seen order. A name keeps the section of the first chain
# that has it.
function _join_names(c1::Chains, args::Chains...)
    nms = names(c1)
    name_map = c1.name_map
    for c in args
        added = setdiff(names(c), nms)
        isempty(added) && continue
        nms = vcat(nms, added)
        name_map =
            merge_union(name_map, map(section -> intersect(section, added), c.name_map))
    end
    filled = setdiff(nms, intersect(names(c1), map(names, args)...))
    isempty(filled) ||
        @info "Chains lacking $(join(filled, ", ")) hold `missing` in the joined chain."
    return nms, name_map
end

# The values of `c` with one column per name in `nms`. A name `c` lacks holds `missing`.
function _aligned_data(c::Chains, nms)
    names(c) == nms && return c.value.data
    dims = (size(c, 1), length(nms), size(c, 3))
    data = Array{Union{Missing,eltype(c.value.data)}}(missing, dims)
    column = Dict(zip(nms, eachindex(nms)))
    data[:, [column[name] for name in names(c)], :] = c.value.data
    return data
end

function _cat(::Val{1}, c1::Chains, args::Chains...)
    # check inputs
    lastiter = last(c1)
    for c in args
        first(c) > lastiter || throw(ArgumentError("iterations have to be sorted"))
        lastiter = last(c)
    end
    chns = chains(c1)
    all(c -> chains(c) == chns, args) || throw(ArgumentError("sets of chains differ"))
    nms, name_map = _join_names(c1, args...)

    # concatenate all chains
    data = mapreduce(c -> _aligned_data(c, nms), vcat, (c1, args...))
    value = AxisArray(
        data;
        iter = mapreduce(range, vcat, args; init = range(c1)),
        var = nms,
        chain = chns,
    )

    return Chains(value, missing, name_map, c1.info)
end

function _cat(::Val{2}, c1::Chains, args::Chains...)
    # check inputs
    rng = range(c1)
    all(c -> range(c) == rng, args) || throw(ArgumentError("chain ranges differ"))
    chns = chains(c1)
    all(c -> chains(c) == chns, args) || throw(ArgumentError("sets of chains differ"))

    # combine names and sections of parameters
    nms = names(c1)
    n = length(nms)
    for c in args
        nms = union(nms, names(c))
        n += length(names(c))
        n == length(nms) || throw(ArgumentError("non-unique parameter names"))
    end

    name_map = mapreduce(c -> c.name_map, merge_union, args; init = c1.name_map)

    # concatenate all chains
    data = mapreduce(c -> c.value.data, hcat, args; init = c1.value.data)
    value = AxisArray(data; iter = rng, var = nms, chain = chns)

    return Chains(value, missing, name_map, c1.info)
end

function _cat(::Val{3}, c1::Chains, args::Chains...)
    # check inputs
    rng = range(c1)
    all(c -> range(c) == rng, args) || throw(ArgumentError("chain ranges differ"))
    nms, name_map = _join_names(c1, args...)

    # concatenate all chains
    data =
        mapreduce(c -> _aligned_data(c, nms), (x, y) -> cat(x, y; dims = 3), (c1, args...))
    value = AxisArray(data; iter = rng, var = nms, chain = 1:size(data, 3))

    # Concatenate times, if available
    starts = mapreduce(
        c -> get(c.info, :start_time, nothing),
        vcat,
        args,
        init = [get(c1.info, :start_time, nothing)],
    )
    stops = mapreduce(
        c -> get(c.info, :stop_time, nothing),
        vcat,
        args,
        init = [get(c1.info, :stop_time, nothing)],
    )
    # Concatenate sampler states too. This is hacky(!) but required upstream in Turing.jl
    # because otherwise you cannot resume multiple-chain sampling.
    spl_states = mapreduce(
        c -> get(c.info, :samplerstate, nothing),
        vcat,
        args,
        init = [get(c1.info, :samplerstate, nothing)],
    )
    other_props = filter(
        x -> !(x in [:start_time, :stop_time, :samplerstate]),
        [propertynames(c1.info)...],
    )
    new_info =
        NamedTuple{tuple(other_props...)}(tuple([c1.info[n] for n in other_props]...))
    new_info =
        merge(new_info, (start_time = starts, stop_time = stops, samplerstate = spl_states))

    return Chains(value, missing, name_map, new_info)
end

"""
    pool_chain(c::Chains)

Combine all chains in `c` into a single chain by concatenating iterations.

Returns a new `Chains` object with a single chain containing all iterations from all chains.
"""
function pool_chain(c::Chains)
    data = c.value.data
    pool_data = reshape(permutedims(data, [1, 3, 2]), :, size(data, 2), 1)
    return Chains(pool_data, names(c), c.name_map; info = c.info)
end

"""
    replacenames(chains::Chains, dict::AbstractDict) 

Replace parameter names by creating a new `Chains` object that shares the same underlying data.

# Examples
```jldoctest
julia> chn = Chains(rand(100, 2, 2), ["one", "two"]);

julia> chn2 = replacenames(chn, "one" => "A");

julia> names(chn2)
2-element Vector{Symbol}:
 :A
 :two

julia> chn3 = replacenames(chn2, Dict("A" => "one", "two" => "B"));

julia> names(chn3) 
2-element Vector{Symbol}:
 :one
 :B
```
"""
replacenames(chains::Chains, dict::AbstractDict) = replacenames(chains, pairs(dict)...)
function replacenames(chains::Chains, old_new::Pair...)
    isempty(old_new) && error("you have to specify at least one replacement")

    # Set new parameter names and a new name map.
    names_of_params = copy(names(chains))
    namemap = deepcopy(chains.name_map)
    for (old, new) in old_new
        symold_symnew = Symbol(old) => Symbol(new)

        replace!(names_of_params, symold_symnew)
        for names in namemap
            replace!(names, symold_symnew)
        end
    end

    value = AxisArray(
        chains.value.data;
        iter = range(chains),
        var = names_of_params,
        chain = 1:size(chains, 3),
    )

    return Chains(value, chains.logevidence, namemap, chains.info)
end
