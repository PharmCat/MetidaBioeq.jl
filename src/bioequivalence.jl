#

getcol = Tables.getcolumn

function nomissing(data, col)
    c = getcol(data, col)
    !any(ismissing, c)
end

function nomissing(data, cols::AbstractVector)
    for col in cols
        if !nomissing(data, col)  return false end
    end
    true
end

function functional_term(f, args...)
    FunctionTerm(
        f,
        term.(args),
        Expr(:call, Symbol(f), args...)
    )
end

"""
    bioequivalence(data;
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
        dropmissingsubj = false,
        dropincompletesubj = false,
        info::Bool = true,
        warns::Bool = true,
        autoseq::Bool = false,
        logt::Bool = true)

* `vars` - variabel's column(s);
* `subject` - subject's column;
* `period` - period's column;
* `formulation` - formulation's column;
* `sequence` -sequence's column;
* `stage` - stage's column;
* `reference` - reference value for `formulation` column;
* `design` - design: "parallel", "2X2", "2X2X2", "2X2X4", ets. (formulations X sequences X periods);
* `seqcheck` - check sequencs; 
* `designcheck` - check design correctness;  
* `dropcheck` - dropuot check;
* `dropmissingsubj` - drop subjects with missing data;
* `dropincompletesubj` - drop subjects with no full sequence data (work only if `seqcheck` = true);
* `info` - show information;
* `warns` - show warnings;
* `autoseq` - try to make sequence collumn;
* `logt` - if `true` (default) data is already log-transformed, else `log()` will be used.

If `dropmissingsubj` or `dropincompletesubj` used - copy of the data will be filtered.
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

    if !isa(vars, Vector{<:Symbol}) 
        if isa(vars, Symbol) vars = [vars] 
        elseif isa(vars, String) vars = [Symbol(vars)] 
        elseif isa(vars, Vector{<:String}) vars = Symbol.(vars) 
        else
            error("Not supported vars type")
        end
    end

    if isa(design, Symbol) design = string(design) end
    if isa(design, String) && design != "parallel" design = uppercase(design) end

    if isa(subject, String) subject = Symbol(subject) end
    if isa(formulation, String) formulation = Symbol(formulation) end
    if isa(period, String) period = Symbol(period) end
    if isa(sequence, String) sequence = Symbol(sequence) end

    dfnames = Symbol.(Tables.columnnames(data))

    fac = [subject, formulation]

    fac ⊆ dfnames || error("Subject or formulation column not found in dataframe!")
    # Check subject and formulation column is categorical
    if isa(Tables.getcolumn(data, subject), AbstractVector{<:Real}) && !isa(Tables.getcolumn(data, subject), AbstractCategoricalArray)
        warns && @warn "Seems subject column is not categorical."
    end
    if isa(Tables.getcolumn(data, formulation), AbstractVector{<:Real}) && !isa(Tables.getcolumn(data, formulation), AbstractCategoricalArray)
        warns && @warn "Seems formulation column is not categorical."
    end

    # Subject column can't have missing data
    nomissing(data, subject) || error("Subject column have missing data")
    # Formulation column can't have missing data
    nomissing(data, formulation) || error("Formulation column have missing data")

    # Unique subjects and formulations
    subjects     = unique(getcol(data, subject))
    formulations = sort!(unique(getcol(data, formulation)))

    subjnum = length(subjects)
    obsnum  = size(data, 1)
    # If reference not defined - first level used as base
    if isnothing(reference)
        info && @info "Reference formulation not specified. First used: \"$(first(formulations))\"."
        reference = first(formulations)
    else
        reference ∈ formulations || error("Reference formulation \"$(reference)\" not found in dataframe.")
    end

    dropout   = nothing

    # For parallel design period and sequence are nothing
    if isnothing(period) && isnothing(sequence) && isnothing(design)
        subjnum == length(Tables.getcolumn(data, subject)) || error("Trial design seems parallel, but subjects not unique!")
        design = "parallel"
        info && @info "Parallel desigh used."
    end

    # check if design is not parallel
    if isnothing(design) || design != "parallel"
        # Period should be defined
        !isnothing(period) || error("Trial design seems NOT parallel, but period is nothing")
        # Sequence should be defined
        autoseq || !isnothing(sequence) || error("Trial design seems NOT parallel, but sequence is `nothing`, autoseq is `false`")
        # 
        period ∈ dfnames || error("Period not found in dataframe!")
        # Check period column is categorical
        if isa(Tables.getcolumn(data, period), AbstractVector{<:Real}) && !isa(Tables.getcolumn(data, period), AbstractCategoricalArray)
            @warn "Seems period column is not categorical."
        end
        # If sequence defined it should be in table
        if !isnothing(sequence)
            sequence ∈ dfnames || error("Sequence not found in dataframe!")
        else
            # Check sequence column is categorical
            if isa(Tables.getcolumn(data, sequence), AbstractVector{<:Real}) && !isa(Tables.getcolumn(data, sequence), AbstractCategoricalArray)
                @warn "Seems sequence column is not categorical."
            end
        end

        periods = sort!(unique(Tables.getcolumn(data, period)))
        push!(fac, period)
        # Period column can't have missing data
        nomissing(data, period) || error("Period column have missing data")
        # Check sequences
        if autoseq || seqcheck
            subjdict = Dict()
            for p in periods
                for i = 1:obsnum
                    if getcol(data, period)[i] == p
                        subj = getcol(data, subject)[i]
                        if haskey(subjdict, subj)
                            subjdict[subj] *= string(getcol(data, formulation)[i])
                        else
                            subjdict[subj] = string(getcol(data, formulation)[i])
                        end
                    end
                end
            end
        end

        if isnothing(sequence) && autoseq
            sequences = unique(values(subjdict))
        elseif isnothing(sequence)
            error("Sequence is nothing, but autoseq is false")
        else
            info && autoseq && @info "autoseq is `true`, but sequence defined - sequence column used"
            sequences = unique(getcol(data, sequence))
            nomissing(data, sequence) || error("Sequence column have missing data")
            push!(fac, sequence)
        end


        if dropcheck
            if !isnothing(vars) && !nomissing(data, vars)
                info && @info "Dropuot(s) found in dataframe!"
                if dropmissingsubj
                    droplists = map(x-> Set(data[findall(ismissing, data[!, x]), subject]), vars)
                    if all(x-> isequal(x, first(droplists)), droplists)
                        sbjdel   = x -> x ∉ first(droplists)
                        data     = filter(subject => sbjdel, data[!, vcat(fac,vars)])
                        subjects = filter(sbjdel, subjects)

                        subjnum  = length(subjects)
                        obsnum   = size(data, 1)
                        info && @info "Dropuot(s) removed!"
                        dropout = false
                    else
                        warns && @warn "Different subjects have missing values for different variables. Dropuot(s) NOT removed!"
                        dropout = true
                    end
                    
                else
                    dropout = true
                end
            elseif !isnothing(vars)
                info && @info "No dropuot(s) found in dataframe!"
                dropout = false
            end
        end

        if seqcheck && !isnothing(sequence)
            delinds = Int[]
            for i = 1:obsnum
                if getcol(data, sequence)[i] != subjdict[getcol(data, subject)[i]]
                    if dropincompletesubj
                        push!(delinds, i)
                        warns && @warn "Sequence error or data is incomplete! \n Subject: $(getcol(data, subject)[i]), Sequence: $(getcol(data, sequence)[i]), auto: $(subjdict[getcol(data, subject)[i]])."
                    else
                        error("Sequence error or data is incomplete! \n Subject: $(getcol(data, subject)[i]), Sequence: $(getcol(data, sequence)[i]), auto: $(subjdict[getcol(data, subject)[i]]), use `seqcheck = false` keyword to disable sequence check.")
                    end
                end
            end
            if dropincompletesubj 
                if length(delinds) > 0
                    data = deepcopy(data[!, vcat(fac,vars)])
                    deleteat!(data, delinds)
                    subjects     = unique(getcol(data, subject))
                    subjnum = length(subjects)
                    obsnum  = size(data, 1)
                    warns && @warn "Removed $(length(delinds)) observaton(s)!"
                end
            end
            if length(unique(length.(sequences))) > 1
                error("Some sequence have different length!")
            end
            info && @info "Sequences looks correct..."
        end

        if isnothing(design)
            info && @info "Trying to find out the design..."
            design = "$(length(formulations))X$(length(sequences))X$(length(periods))"
            info && @info  "Seems design type is: $design"
        elseif designcheck
            if design == "2X2" design = "2X2X2" end
            spldes = split(design, "X")
            if length(spldes) != 3 error("Unknown design type. Use fXsXp format or \"2Х2\".") end
            if length(formulations) != parse(Int, spldes[1]) error("Design error: formulations count wrong!") end
            if length(sequences) != parse(Int, spldes[2]) error("Design error: sequences count wrong!") end
            if length(periods) != parse(Int, spldes[3]) error("Design error: periods count wrong! length(periods) = $(length(periods)), desigh = $design , use `designcheck = false` keyword to disable design check.") end
            info && @info "Design type seems fine..."
        end
    else
        periods   = []
        sequences = []
    end

    if !isnothing(stage)
        stage ⊆ dfnames || error("Stage column not found in dataframe!")
        if !(design in ["parallel", "2X2", "2X2X2"]) @warn "Stage is defined but design not equal \"parallel\", \"2X2\" or \"2X2X2\"." end
    end

    Bioequivalence(
        vars,
        data,
        design,
        dropout,
        subject,
        period,
        formulation,
        sequence,
        stage,
        reference,
        subjects,
        periods,
        formulations,
        sequences,
        logt)
end

"""
    makeseq(data;
        subject = :subject,
        period = :period,
        formulation = :formulation)

Make sequence vector from `data` and `subject`, `period`, `formulation` columns.
"""
function makeseq(data;
    subject = :subject,
    period = :period,
    formulation = :formulation)

    dfnames = Symbol.(Tables.columnnames(data))

    subject ∈ dfnames     || error("Subject column not found in dataframe!")
    period ∈ dfnames      || error("Period column not found in dataframe!")
    formulation ∈ dfnames || error("Formulation column not found in dataframe!")
    # Subject column can't have missing data
    nomissing(data, subject)     || error("Subject column have missing data")
    # Formulation column can't have missing data
    nomissing(data, formulation) || error("Formulation column have missing data")
    # Period column can't have missing data
    nomissing(data, period)      || error("Period column have missing data")

    # Unique periods
    periods      = sort!(unique(getcol(data, period)))

    obsnum  = size(data, 1)

    subjdict = Dict()
    for p in periods
        for i = 1:obsnum
            if getcol(data, period)[i] == p
                subj = getcol(data, subject)[i]
                if haskey(subjdict, subj)
                    subjdict[subj] *= string(getcol(data, formulation)[i])
                else
                    subjdict[subj] = string(getcol(data, formulation)[i])
                end
            end
        end
    end
    map(x-> subjdict[x], getcol(data, subject))
end


function models_create(be, estimator, design = "auto")
    if design == "parallel"
         if be.logt
            return [FormulaTerm(term(i), term(be.formulation)) for i in be.vars]
        else
            return [FormulaTerm(functional_term(log, i), term(be.formulation))  for i in be.vars]
        end
    end


    if estimator == "glm"
        if be.logt
            return [FormulaTerm(term(i), term(be.formulation) + term(be.period) + term(be.sequence) + term(be.subject)) for i in be.vars]
        else
            return [FormulaTerm(functional_term(log, i), term(be.formulation) + term(be.period) + term(be.sequence) + term(be.subject)) for i in be.vars]
        end
    elseif estimator == "met"
        if be.logt
            return [FormulaTerm(term(i), term(be.formulation) + term(be.period) + term(be.sequence))  for i in be.vars]
        else
            return [FormulaTerm(functional_term(log, i), term(be.formulation) + term(be.period) + term(be.sequence)) for i in be.vars]
        end
    elseif estimator == "mm"
        if be.logt
            return [FormulaTerm(term(i), term(be.formulation) + term(be.period) + term(be.sequence) + functional_term(|, 1, be.subject))  for i in be.vars]
        else
            return [FormulaTerm(functional_term(log, i), term(be.formulation) + term(be.period) + term(be.sequence) + functional_term(|, 1, be.subject))  for i in be.vars]
        end
    else
        error("Unknown estimator!")
    end
end

"""
    estimate(be; estimator = "auto", method = "auto", supresswarn = false, alpha = 0.05)

`method` - Model settings.

* if `method == "auto"` than method `A` used for "2X2" and "2X2X2"  designes, method `P` for "parallel" design and method `B` for any other.

*Methods:*

* `A` using GLM and model `@formula(var ~ formulation + period + sequence + subject)`
* `B` using MixedModels and model `@formula(var ~ formulation + period + sequence + (1|subject))` or Metida and model `@lmmformula(v ~ formulation + period + sequence, random = 1|subject:SI)`
* `C` using Metida and model `@lmmformula(v ~ formulation + period + sequence, random = formulation|subject:CSH, repeated = formulation|subject:DIAG)`
* `P` using GLM and model `@formula(var ~ formulation)`

`estimator` - Estimator settings.

* if `estimator == "auto"` than GLM used for "parallel" design; for "2X2" design used GLM if no droputs and MixedModels if `dropout == true`; for other designes with method `C` Metida used and MixedModel for other cases.

*Estimators:*

* "glm" for GLM (https://juliastats.org/GLM.jl/stable/)
* "mm" for MixedModels (https://juliastats.org/MixedModels.jl/stable/)
* "met" for Metida (https://pharmcat.github.io/Metida.jl/stable/)

*Other autosettings:*

If design is "parallel" `estimator` set as "glm" and `method` as "P".


If design is "2X2" and method is "P" or "C" than if `estimator` == "glm" method set as "A" and "B" for other estimators. 


If design not "parallel" or "2X2": 

if method not "A", "B" or "C" than set as "A" for "glm" ann as B for other estimators;

if `estimator` == "glm" and `method` == "B" than `estimator` set as "mm", if `estimator` == "glm" or "mm" and `method` == "C" than `estimator` set as "met".

* supresswarn - supress all warnings;

* alpha - alpha level for TOST CI estimation  (alpha = 0.05 means that a 90% confidence interval will be calculated). 

!!! danger
    CI level = 1 - 2alpha

Reference:

EMA: [GUIDELINE ON THE INVESTIGATION OF BIOEQUIVALENCE](https://www.ema.europa.eu/en/documents/scientific-guideline/guideline-investigation-bioequivalence-rev1_en.pdf)

EMA: [GUIDELINE ON THE INVESTIGATION OF BIOEQUIVALENCE, Annex I](https://www.ema.europa.eu/en/documents/other/31-annex-i-statistical-analysis-methods-compatible-ema-bioequivalence-guideline_en.pdf)

"""
function estimate(be; estimator = "auto", method = "auto", supresswarn = false, alpha = 0.05, rsabe = :none, ntid = false)

    length(be.formulations) > 2 &&  error("More than 2 formulations not supported yet")
    design = be.design
    if method == "auto"
        if design in ("2X2", "2X2X2") 
            method = "A" 
        elseif design == "parallel" 
            method = "P"
        else
            method = "B"  
        end
    end
    # Define estimator: MixedModel / Metida / GLM
    if estimator == "auto" 
        if design == "parallel" 
            estimator = "glm"
        else
            # Check DS correctness, mixed modela used for incomplete data
            if  design in ("2X2", "2X2X2") 
                dropout = isnothing(be.dropout) ? !nomissing(be.data, be.vars) : be.dropout
                if dropout
                    estimator = "mm"
                else
                    estimator = "glm"
                end
            else
                if method == "C"
                    estimator = "met"
                else
                    estimator = "mm"
                end
            end

        end
    end
    ##############################
    # MODEL SELECTION
    ##############################
    if design == "parallel"

        if estimator != "glm" && !supresswarn @warn("Design is parallel, but estimator not GLM, GLM will be used!") end 
        if method != "P" && !supresswarn @warn("Method not P (parallel), for parallel simple GLM model will be used!") end
        estimator = "glm"
        method = "P"

        models = models_create(be, estimator, design) 

    elseif design in ("2X2", "2X2X2") 

        if method in ("P", "C") 
            method == "C" && !supresswarn && @warn("Method C can't be used with 2X2 design!")
            method == "P" && !supresswarn && @warn("Method for parallel design can't be used with 2X2 design!")
            if estimator == "glm"
                !supresswarn && @warn("Method A will be used!")
                method = "A"
            else
                !supresswarn && @warn("Method B will be used!")
                method = "B"
            end
        end
  
        models = models_create(be, estimator) 
        
    else
        if !(method in ("A", "B", "C"))
            if estimator == "glm" 
                !supresswarn && @warn("Method P or unknown, method changed to \"A\"!")
                method = "A"
            else
                !supresswarn && @warn("Method P or unknown, method changed to \"B\"!")
                method = "B"
            end
        end 
        if estimator == "glm" && method == "B"
            !supresswarn && @warn("Method B used, estimator changed to MixedModels.jl!")
            estimator = "mm"
        elseif estimator == "glm" && method == "C"
            !supresswarn && @warn("Method C used, estimator changed to Metida.jl!")
            estimator = "met"
        elseif estimator == "mm" && method == "C"
            !supresswarn && @warn("Method C used, estimator changed to Metida.jl!")
            estimator = "met"
        end

        models = models_create(be, estimator) 
    end
    
    if rsabe != :none && design in ("parallel", "2X2", "2X2X2") && !supresswarn @warn("rsabe option used with unsupported design, nothing will be done!") end

    ####################################
    # ESTIMATION (fitting)
    ####################################
    df     = DataFrame(Parameter = String[], Metric = String[], PE = Float64[], SE = Float64[], DF = Float64[], lnLCI = Float64[], lnUCI = Float64[], GMR = Float64[], LCI = Float64[], UCI = Float64[], level = Float64[])
    dfdict = Dict{Symbol, DataFrame}(:result => df)
    # If GLM used 
    if estimator == "glm"

        results = [fit(LinearModel, m, be.data; contrasts = Dict(be.formulation => DummyCoding(base = be.reference)), dropcollinear = true) for m in models]
        dfvar = dfdict[:var] = DataFrame(Parameter = String[], Metric = String[],  σ²= Float64[], CV = Float64[])

            for i in results
                DF = dof_residual(i)
                CI = confint(i, 1-2alpha)[2,:]
                PE = coef(i)[2]
                #std errors
                sevec = stderror(i)   
                push!(df, (string(coefnames(i)[2], " - ", be.reference),
                    coefnames(i.mf.f.lhs),
                    PE,
                    sevec[2],
                    DF,
                    CI[1],
                    CI[2],
                    exp(PE)*100,
                    exp(CI[1])*100,
                    exp(CI[2])*100,
                    (1-2alpha)*100
                    ))

                σ²  = GLM.dispersion(i.model, true)
                push!(dfvar, (string(coefnames(i)[2], " - ", be.reference),
                coefnames(i.mf.f.lhs),
                σ²,
                cvfromvar(σ²) * 100
                ))
            end

    # If Metida Used
    elseif estimator == "met"

        dfvar = dfdict[:var] = DataFrame(Parameter = String[], Metric = String[], Source = String[], σ²= Float64[], CV = Float64[])

        if method == "B"
           
            results = [fit!(LMM(m, be.data;
            random = Metida.VarEffect(functional_term(|, 1, be.subject), Metida.SI), 
            contrasts = Dict(be.formulation => DummyCoding(base = be.reference)))) for m in models]
            
        elseif method == "C"

            results = [fit!(LMM(m, be.data; 
            random = Metida.VarEffect(functional_term(|, be.formulation, be.subject), Metida.CSH),
            repeated = Metida.VarEffect(functional_term(|, be.formulation, be.subject), Metida.DIAG),
            contrasts = Dict(be.formulation => DummyCoding(base = be.reference)))) for m in models]
            
        else
            error("Method A used or unknown method!")
        end
        # Take resulst from models
        
        for i in results
            DF = dof_satter(i, 2)
            dist = TDist(DF)
            PE = coef(i)[2]
            SE = stderror(i)[2]
            lnLCI = PE - SE * quantile(dist, 1-alpha)
            lnUCI = PE + SE * quantile(dist, 1-alpha)
            push!(df, (string(coefnames(i)[2], " - ", be.reference),
                responsename(i),
                PE,
                SE,
                DF,
                lnLCI,
                lnUCI,
                exp(PE)*100,
                exp(lnLCI)*100,
                exp(lnUCI)*100,
                (1-2alpha)*100
                ))
            for t = length(i.covstr.rcnames)-length(be.formulations)+1:length(i.covstr.rcnames)
                σ² = i.result.theta[t]^2
                push!(dfvar, (string(coefnames(i)[2], " - ", be.reference),
                    responsename(i),
                    i.covstr.rcnames[t],
                    σ²,
                    cvfromvar(σ²) * 100
                    ))

            end
        end

    # If MixedModels Used
    elseif estimator == "mm"
        dfvar = dfdict[:var] = DataFrame(Parameter = String[], Metric = String[], Source = String[], σ²= Float64[], CV = Float64[])
        
        results = [fit(MixedModel, m, be.data; 
        contrasts = Dict(be.formulation => DummyCoding(base = be.reference)),
        REML=true
        ) for m in models]

        for i in results
            DF = nobs(i) - rank(hcat(i.X, i.reterms[1]))
            dist = TDist(DF)
            PE = coef(i)[2]
            SE = stderror(i)[2]
            lnLCI = PE - SE * quantile(dist, 1-alpha)
            lnUCI = PE + SE * quantile(dist, 1-alpha)

            push!(df, (string(coefnames(i)[2], " - ", be.reference),
                responsename(i),
                PE,
                SE,
                DF,
                lnLCI,
                lnUCI,
                exp(PE)*100,
                exp(lnLCI)*100,
                exp(lnUCI)*100,
                (1-2alpha)*100
                ))
            
            σ² = dispersion(i, true)
            push!(dfvar, (string(coefnames(i)[2], " - ", be.reference),
                responsename(i),
                "CVw",
                σ²,
                cvfromvar(σ²) * 100
                ))

        end

    end

    if rsabe != :none && !(design in ("parallel", "2X2", "2X2X2")) 
        if !(rsabe in (:ema, :fda, :eeu)) rsabe = :unknown end
        cvdf = dfdict[:scaled_ci] = DataFrame(Metric = String[], Reference = String[], σ²= Float64[], CV = Float64[], Method = String[], LCIL = Float64[], UCIL = Float64[] )

        if be.logt
            cv_models = [FormulaTerm(term(i), term(be.period) + term(be.sequence) + term(be.subject))  for i in be.vars]
        else
            cv_models = [begin
            rfo = FormulaTerm(0, term(be.period) + term(be.sequence) + term(be.subject)) 
            lhs = functional_term(log, i)
            FormulaTerm(lhs, rfo.rhs)
            end for i in be.vars]
        end
        cv_data = filter(be.formulation => x -> x == be.reference, be.data)

        cv_results = [fit(LinearModel, m, cv_data; dropcollinear = true) for m in cv_models]

        for cvr in cv_results
            σ²  = GLM.dispersion(cvr.model, true)
            s_wr = sqrt(σ²)
            cv_w = cvfromvar(σ²) * 100

            if rsabe in (:ema, :eeu) 
                lcil = cv_w > 30 ? max(69.84,  round(exp(-0.760 * s_wr) * 100, digits = 2)) : 80.0
                ucil = cv_w > 30 ? min(143.19, round(exp(0.760 * s_wr) * 100, digits = 2))  : 125.00
            elseif rsabe == :fda 
                if ntid
                    lcil = round(exp(log(0.9) / 0.1 * s_wr) * 100, digits = 2)
                    ucil = round(exp(-log(0.9) / 0.1 * s_wr) * 100, digits = 2)
                else
                    lcil = cv_w >= 30 ? round(exp(-0.893 * s_wr) * 100, digits = 2) : 80.0
                    ucil = cv_w >= 30 ? round(exp(0.893 * s_wr) * 100, digits = 2) : 125.00
                end
            else
                rsabe = :unknown
                lcil = NaN
                ucil = NaN
            end

            push!(cvdf, (
                coefnames(cvr.mf.f.lhs),
                string(be.reference),
                σ²,
                cv_w,
                string(rsabe),
                lcil, 
                ucil,
                ))
        end

    end

    

    BEResults(be, results, dfdict, estimator, method)
end

"""
    result(beres::BEResults)

Returns dataframe with bioequivalence results.
"""
function result(beres::BEResults)
    beres.df[:result]
end

"""
    variance(beres::BEResults)

Returns dataframe with variance.
"""
function variance(beres::BEResults)
    beres.df[:var]
end