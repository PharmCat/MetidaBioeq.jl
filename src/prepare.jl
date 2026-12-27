function _column_name(value)
    return value isa String ? Symbol(value) : value
end

function _unique_internal_name(data, base::Symbol)
    name = base
    names = propertynames(data)
    while name in names
        name = Symbol("_", name)
    end
    return name
end

function _reference_value(reference, formulations)
    isnothing(reference) && return first(formulations)
    index = findfirst(x -> string(x) == string(reference), formulations)
    isnothing(index) && throw(ArgumentError("Reference formulation \"$(reference)\" not found in dataframe."))
    return formulations[index]
end

function _subject_keys(data, subject, sequence)
    isnothing(sequence) && return collect(getcol(data, subject))
    return collect(zip(getcol(data, sequence), getcol(data, subject)))
end

function _subject_keys(be::Bioequivalence)
    return _subject_keys(be.data, be.subject, be.sequence)
end

function _nested_subject_ids!(data, subject, sequence, nested_subject)
    keys = _subject_keys(data, subject, sequence)
    levels = unique(keys)
    indices = Dict{Any, Int}(key => index for (index, key) in enumerate(levels))
    data[!, nested_subject] = categorical([indices[key] for key in keys])
    return nothing
end

function _check_design(design, formulations, sequences, periods)
    design == "2X2" && (design = "2X2X2")
    parts = split(design, "X")
    length(parts) == 3 || throw(ArgumentError("Unknown design type. Use fXsXp format or \"2X2\"."))
    counts = try
        parse.(Int, parts)
    catch
        throw(ArgumentError("Unknown design type. Use integer fXsXp format."))
    end
    length(formulations) == counts[1] || throw(ArgumentError("Design error: formulations count wrong!"))
    length(sequences) == counts[2] || throw(ArgumentError("Design error: sequences count wrong!"))
    length(periods) == counts[3] || throw(ArgumentError("Design error: periods count wrong!"))
    return design
end

"""
    bioequivalence(data; vars, subject, formulation, kwargs...)

Prepare a Tables-compatible dataset for a two-formulation bioequivalence analysis.

`logt=true` means that every response in `vars` is already natural-log transformed.
If `autoseq=true` and `sequence=nothing`, an internal sequence column is generated.
`dropmissingsubj=true` removes subject-within-sequence profiles with missing responses
when the same profiles are missing for every response. `dropincompletesubj=true`
removes every observation for profiles whose declared and observed sequences disagree.
The same `(sequence, subject)` keys are used by filtering and FDA calculations.

Period values are categorical factors in the internal data copy, including numeric
input. For controlled analyses, specify `reference` and `logt` explicitly according
to the SAP. Two-stage analysis is not implemented; a non-`nothing` `stage` is rejected.
Filtering creates an internal DataFrame and does not modify the input table.
"""
function bioequivalence(data;
    vars = nothing,
    subject::Union{String, Symbol},
    period::Union{String, Symbol, Nothing} = nothing,
    formulation::Union{String, Symbol},
    sequence::Union{String, Symbol, Nothing} = nothing,
    stage::Union{String, Symbol, Nothing} = nothing,
    reference::Union{String, Symbol, Nothing} = nothing,
    design::Union{String, Symbol, Nothing} = nothing,
    io::IO = stdout,
    seqcheck::Bool = true,
    designcheck::Bool = true,
    dropcheck::Bool = true,
    dropmissingsubj::Bool = false,
    dropincompletesubj::Bool = false,
    info::Bool = true,
    warns::Bool = true,
    autoseq::Bool = false,
    logt::Bool = true)

    !isnothing(stage) && throw(ArgumentError("Two-stage analysis is not supported; stage must be `nothing`."))
    dropincompletesubj && !seqcheck && throw(ArgumentError("dropincompletesubj requires seqcheck=true"))

    vars = if vars isa Symbol || vars isa String
        [Symbol(vars)]
    elseif vars isa AbstractVector && !isempty(vars) && all(x -> x isa Symbol || x isa String, vars)
        Symbol.(vars)
    else
        throw(ArgumentError("vars must be a column name or a nonempty vector of column names"))
    end

    subject = _column_name(subject)
    formulation = _column_name(formulation)
    period = _column_name(period)
    sequence = _column_name(sequence)
    design = isnothing(design) ? nothing : string(design)
    if !isnothing(design)
        design = lowercase(design) == "parallel" ? "parallel" : uppercase(design)
    end

    data = DataFrame(data, copycols=true)
    dfnames = propertynames(data)
    required = [subject; formulation; vars]
    all(x -> x in dfnames, required) || throw(ArgumentError("Subject, formulation or response column not found in dataframe!"))
    nomissing(data, subject) || throw(ArgumentError("Subject column has missing data"))
    nomissing(data, formulation) || throw(ArgumentError("Formulation column has missing data"))
    nrow(data) > 0 || throw(ArgumentError("Dataframe is empty"))

    for column in (subject, formulation)
        values = getcol(data, column)
        if values isa AbstractVector{<:Real} && !(values isa AbstractCategoricalArray)
            warns && @warn "Seems $column column is not categorical."
        end
    end

    subjects = unique(getcol(data, subject))
    formulations = sort!(unique(getcol(data, formulation)))
    reference_was_nothing = isnothing(reference)
    reference = _reference_value(reference, formulations)
    if reference_was_nothing
        info && @info "Reference formulation not specified. First used: \"$reference\"."
    end

    if isnothing(period) && isnothing(sequence) && isnothing(design)
        design = "parallel"
        info && @info "Parallel design used."
    end

    if design == "parallel"
        length(subjects) == nrow(data) || throw(ArgumentError("Parallel design requires exactly one observation per subject"))
        periods = []
        sequences = []
        nested_subject = subject
    else
        isnothing(period) && throw(ArgumentError("Trial design seems NOT parallel, but period is nothing"))
        period in dfnames || throw(ArgumentError("Period not found in dataframe!"))
        nomissing(data, period) || throw(ArgumentError("Period column has missing data"))
        isnothing(sequence) && !autoseq && throw(ArgumentError("Sequence is nothing, but autoseq is false"))
        if !isnothing(sequence)
            sequence in dfnames || throw(ArgumentError("Sequence not found in dataframe!"))
            nomissing(data, sequence) || throw(ArgumentError("Sequence column has missing data"))
        end

        values = getcol(data, period)
        if values isa AbstractVector{<:Real} && !(values isa AbstractCategoricalArray)
            warns && @warn "Numeric period column was converted to a categorical factor."
        end
        data[!, period] = categorical(collect(values))

        duplicate_key = isnothing(sequence) ? [subject, period] : [subject, sequence, period]
        any(nonunique(data, duplicate_key)) && throw(ArgumentError("Duplicate subject-sequence-period observations are not supported"))
        if isnothing(sequence)
            observed = makeseq(data; subject=subject, period=period, formulation=formulation)
        else
            sequence_subject = _unique_internal_name(data, :__bioeq_sequence_subject)
            data[!, sequence_subject] = string.(getcol(data, subject), "/", getcol(data, sequence))
            observed = makeseq(data; subject=sequence_subject, period=period, formulation=formulation)
        end
        if isnothing(sequence)
            sequence = _unique_internal_name(data, :__bioeq_sequence)
            data[!, sequence] = observed
            info && @info "Sequence column generated internally."
        end

        nested_subject = _unique_internal_name(data, :__bioeq_subject)
        if seqcheck
            mismatch = findall(string.(observed) .!= string.(getcol(data, sequence)))
            if !isempty(mismatch)
                keys = _subject_keys(data, subject, sequence)
                badkeys = unique(keys[mismatch])
                if dropincompletesubj
                    keep = .!in.(keys, Ref(badkeys))
                    data = data[keep, :]
                    subjects = unique(getcol(data, subject))
                    warns && @warn "Removed $(length(badkeys)) incomplete or inconsistent subject-within-sequence profile(s)!"
                else
                    firstrow = first(mismatch)
                    throw(ArgumentError("Sequence error or data are incomplete for subject $(getcol(data, subject)[firstrow]); use dropincompletesubj=true to remove such subjects"))
                end
            end
        end
        nrow(data) > 0 || throw(ArgumentError("No complete subjects remain after filtering"))

        periods = sort!(unique(getcol(data, period)))
        sequences = unique(getcol(data, sequence))
        length(unique(length.(sequences))) == 1 || throw(ArgumentError("Some sequences have different length!"))
        _nested_subject_ids!(data, subject, sequence, nested_subject)
    end

    analysis_keys = design == "parallel" ? _subject_keys(data, subject, nothing) : _subject_keys(data, subject, sequence)
    missing_subjects = map(vars) do var
        Set(analysis_keys[findall(ismissing, getcol(data, var))])
    end
    hasdropout = any(!isempty, missing_subjects)
    dropout = hasdropout
    if hasdropout && dropcheck && info
        @info "Dropout(s) found in dataframe!"
    end
    if hasdropout && dropmissingsubj
        if all(x -> isequal(x, first(missing_subjects)), missing_subjects)
            remove = first(missing_subjects)
            keep = .!in.(analysis_keys, Ref(remove))
            data = data[keep, :]
            subjects = unique(getcol(data, subject))
            dropout = false
            info && @info "Dropout(s) removed!"
        else
            warns && @warn "Different subjects have missing values for different variables. Dropuot(s) NOT removed!"
        end
    elseif !hasdropout && dropcheck && info
        @info "No dropuot(s) found in dataframe!"
    end

    subjects = unique(getcol(data, subject))
    formulations = sort!(unique(getcol(data, formulation)))
    reference in formulations || throw(ArgumentError("Reference formulation is absent after filtering"))
    if design != "parallel"
        periods = sort!(unique(getcol(data, period)))
        sequences = unique(getcol(data, sequence))
        _nested_subject_ids!(data, subject, sequence, nested_subject)
    end

    if isnothing(design)
        design = "$(length(formulations))X$(length(sequences))X$(length(periods))"
        info && @info "Design type inferred as $design"
    elseif designcheck && design != "parallel"
        design = _check_design(design, formulations, sequences, periods)
    end

    return Bioequivalence(vars, data, design, dropout, subject, period, formulation,
        sequence, nothing, reference, subjects, periods, formulations, sequences, logt, nested_subject)
end
