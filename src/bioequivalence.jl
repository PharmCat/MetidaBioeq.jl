#

const getcol = Tables.getcolumn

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
            return [FormulaTerm(term(i), term(be.formulation) + term(be.period) + term(be.sequence) + term(be.nested_subject)) for i in be.vars]
        else
            return [FormulaTerm(functional_term(log, i), term(be.formulation) + term(be.period) + term(be.sequence) + term(be.nested_subject)) for i in be.vars]
        end
    elseif estimator == "met"
        if be.logt
            return [FormulaTerm(term(i), term(be.formulation) + term(be.period) + term(be.sequence))  for i in be.vars]
        else
            return [FormulaTerm(functional_term(log, i), term(be.formulation) + term(be.period) + term(be.sequence)) for i in be.vars]
        end
    elseif estimator == "mm"
        if be.logt
            return [FormulaTerm(term(i), term(be.formulation) + term(be.period) + term(be.sequence) + functional_term(|, 1, be.nested_subject))  for i in be.vars]
        else
            return [FormulaTerm(functional_term(log, i), term(be.formulation) + term(be.period) + term(be.sequence) + functional_term(|, 1, be.nested_subject))  for i in be.vars]
        end
    else
        error("Unknown estimator!")
    end
end

function _resolve_model(be, method, estimator)
    method in ("auto", "A", "B", "C", "P") || throw(ArgumentError("Unknown method: $method"))
    estimator in ("auto", "glm", "mm", "met") || throw(ArgumentError("Unknown estimator: $estimator"))

    if be.design == "parallel"
        method in ("auto", "P") || throw(ArgumentError("Parallel design requires method=\"P\""))
        estimator in ("auto", "glm") || throw(ArgumentError("Parallel design requires estimator=\"glm\""))
        return "P", "glm"
    end

    if be.design in ("2X2", "2X2X2")
        method == "P" && throw(ArgumentError("Method P is not applicable to a crossover design"))
        method == "C" && throw(ArgumentError("Method C is not applicable to a 2x2 design"))
        if method == "auto"
            method = estimator in ("mm", "met") ? "B" : "A"
        end
        if method == "A"
            estimator in ("auto", "glm") || throw(ArgumentError("Method A requires estimator=\"glm\""))
            return "A", "glm"
        end
        estimator == "glm" && throw(ArgumentError("Method B requires estimator=\"mm\" or \"met\""))
        estimator = estimator == "auto" ? "mm" : estimator
        return "B", estimator
    end

    method == "P" && throw(ArgumentError("Method P is only applicable to a parallel design"))
    if method == "auto"
        method = estimator == "glm" ? "A" : "B"
    end
    if method == "A"
        estimator in ("auto", "glm") || throw(ArgumentError("Method A requires estimator=\"glm\""))
        return "A", "glm"
    elseif method == "B"
        estimator == "glm" && throw(ArgumentError("Method B requires estimator=\"mm\" or \"met\""))
        estimator = estimator == "auto" ? "mm" : estimator
        return "B", estimator
    end
    estimator in ("auto", "met") || throw(ArgumentError("Method C requires estimator=\"met\""))
    return "C", "met"
end

"""
    estimate(be; estimator="auto", method="auto", supresswarn=false,
        alpha=0.05, rsabe=:none, ntid=false, scaled_vars=nothing,
        endpoint_types=nothing)

Fit the selected bioequivalence model for every response in `be.vars`.

Methods are A (fixed GLM), B (random subject intercept), C (CSH random
formulation by subject plus DIAG repeated formulation), and P (parallel GLM).
Subject effects use subject-within-sequence keys. `alpha=0.05` gives a 90% CI;
all other finite values must satisfy `0 < alpha < 0.5`.

`rsabe=:ema` and `:eeu` apply ABEL with reference-only within-subject variance.
They require explicit `scaled_vars` and `endpoint_types` classifying every response
as Cmax or AUC. Only responses classified as Cmax may be scaled. Both CI containment
and GMR within 80-125% are evaluated; other responses retain conventional limits.
`rsabe=:fda` applies the FDA 2026 HVD algorithm with Howe's approximation and
ABE fallback. Adding `ntid=true` selects the fully replicated NTID criterion,
which additionally requires conventional ABE and the F variability comparison.

Method/estimator combinations that do not implement the named model raise
`ArgumentError`; in particular, method A always uses fixed-effects GLM.
The returned `BEResults.df` contains `:result`, `:var`, `:model`, `:diagnostics`,
and `:decision`. `:model` records requested/effective choices and formulas.
Decisions are `:pass`, `:fail`, or `:not_evaluable` with a reason, estimate source,
and DF method. Scaled components are available under `:scaled_ci` when requested.
For FDA criteria, `EstimateSource="fda_subject_contrasts"` distinguishes their
CI from the auxiliary fitted model in `:result`.

References: FDA Statistical Approaches to Establishing Bioequivalence (May 2026),
EMA Rev.1 and Annex I, and EAEU Decision No. 85.
"""
function estimate(be; estimator = "auto", method = "auto", supresswarn = false, alpha = 0.05, rsabe = :none, ntid = false, scaled_vars = nothing, endpoint_types = nothing)

    alpha isa Real && isfinite(alpha) && 0 < alpha < 0.5 || throw(ArgumentError("alpha must be finite and satisfy 0 < alpha < 0.5"))
    rsabe in (:none, :ema, :eeu, :fda) || throw(ArgumentError("Unknown rsabe criterion: $rsabe"))
    !ntid || rsabe == :fda || throw(ArgumentError("ntid=true requires rsabe=:fda"))
    rsabe == :none || !(be.design in ("parallel", "2X2", "2X2X2")) || throw(ArgumentError("Scaled criteria require a supported replicate design"))
    length(be.formulations) > 2 &&  error("More than 2 formulations not supported yet")
    for var in be.vars
        _response_mask(be, var)
    end
    if rsabe in (:ema, :eeu)
        _check_abel_design(be)
        scaled_vars = if scaled_vars isa Symbol || scaled_vars isa String
            [Symbol(scaled_vars)]
        elseif scaled_vars isa AbstractVector && !isempty(scaled_vars)
            Symbol.(scaled_vars)
        else
            throw(ArgumentError("ABEL requires explicit scaled_vars (for example, the Cmax response)"))
        end
        all(x -> x in be.vars, scaled_vars) || throw(ArgumentError("scaled_vars must be present in be.vars"))
        endpoints = _endpoint_types(be, endpoint_types)
        all(var -> endpoints[var] == :cmax, scaled_vars) ||
            throw(ArgumentError("EMA/EAEU ABEL scaling is supported only for responses classified as Cmax"))
    end
    requested_method = method
    requested_estimator = estimator
    method, estimator = _resolve_model(be, method, estimator)
    models = models_create(be, estimator, be.design)
    


    ####################################
    # ESTIMATION (fitting)
    ####################################
    df     = DataFrame(Parameter = String[], Metric = String[], PE = Float64[], SE = Float64[], DF = Float64[], lnLCI = Float64[], lnUCI = Float64[], GMR = Float64[], LCI = Float64[], UCI = Float64[], level = Float64[])
    dfdict = Dict{Symbol, DataFrame}(:result => df)
    dfdict[:model] = DataFrame(
        Metric = string.(be.vars),
        RequestedMethod = fill(string(requested_method), length(models)),
        RequestedEstimator = fill(string(requested_estimator), length(models)),
        EffectiveMethod = fill(method, length(models)),
        EffectiveEstimator = fill(estimator, length(models)),
        Formula = string.(models),
        DFMethod = fill(estimator == "glm" ? "residual" : estimator == "mm" ? "rankXZ" : "Satterthwaite", length(models)),
    )
    # If GLM used 
    if estimator == "glm"

        results = [fit(LinearModel, m, be.data; contrasts = Dict(be.formulation => DummyCoding(base = be.reference)), dropcollinear = true) for m in models]
        dfvar = dfdict[:var] = DataFrame(Parameter = String[], Metric = String[],  σ²= Float64[], CV = Float64[])

            for i in results
                DF = dof_residual(i)
                formulation_index = _formulation_index(i, be)
                CI = confint(i; level=1-2alpha)[formulation_index,:]
                PE = coef(i)[formulation_index]
                #std errors
                sevec = stderror(i)   
                push!(df, (string(coefnames(i)[formulation_index], " - ", be.reference),
                    coefnames(i.mf.f.lhs),
                    PE,
                    sevec[formulation_index],
                    DF,
                    CI[1],
                    CI[2],
                    exp(PE)*100,
                    exp(CI[1])*100,
                    exp(CI[2])*100,
                    (1-2alpha)*100
                    ))

                σ²  = GLM.dispersion(i.model, true)
                push!(dfvar, (string(coefnames(i)[formulation_index], " - ", be.reference),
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
            random = Metida.VarEffect(functional_term(|, 1, be.nested_subject), Metida.SI),
            contrasts = Dict(be.formulation => DummyCoding(base = be.reference)))) for m in models]
            
        elseif method == "C"

            results = [fit!(LMM(m, be.data; 
            random = Metida.VarEffect(functional_term(|, be.formulation, be.nested_subject), Metida.CSH),
            repeated = Metida.VarEffect(functional_term(|, be.formulation, be.nested_subject), Metida.DIAG),
            contrasts = Dict(be.formulation => DummyCoding(base = be.reference)))) for m in models]
            
        else
            error("Method A used or unknown method!")
        end
        # Take resulst from models
        
        for i in results
            formulation_index = _formulation_index(i, be)
            DF = dof_satter(i, formulation_index)
            PE = coef(i)[formulation_index]
            SE = stderror(i)[formulation_index]
            lnLCI, lnUCI = _t_confidence_interval(PE, SE, DF, alpha)
            push!(df, (string(coefnames(i)[formulation_index], " - ", be.reference),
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
                push!(dfvar, (string(coefnames(i)[formulation_index], " - ", be.reference),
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
            formulation_index = _formulation_index(i, be)
            DF = nobs(i) - rank(hcat(i.X, i.reterms[1]))
            PE = coef(i)[formulation_index]
            SE = stderror(i)[formulation_index]
            lnLCI, lnUCI = _t_confidence_interval(PE, SE, DF, alpha)

            push!(df, (string(coefnames(i)[formulation_index], " - ", be.reference),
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
            push!(dfvar, (string(coefnames(i)[formulation_index], " - ", be.reference),
                responsename(i),
                "CVw",
                σ²,
                cvfromvar(σ²) * 100
                ))

        end

    end

    fda_decision = nothing
    if rsabe in (:ema, :eeu)
        cvdf = dfdict[:scaled_ci] = _reference_variability(be, scaled_vars)
        for row in eachrow(cvdf)
            s_wr = sqrt(row.σ²)
            cv_w = row.CV
            row.Method = string(rsabe)
            scaling_allowed = _abel_scaling_allowed(cv_w)
            row.LCIL = scaling_allowed ? max(69.84, round(exp(-0.760 * s_wr) * 100, digits=2)) : 80.0
            row.UCIL = scaling_allowed ? min(143.19, round(exp(0.760 * s_wr) * 100, digits=2)) : 125.0
        end
    elseif rsabe == :fda
        fda_decision = _fda_decision(be, alpha, ntid)
        dfdict[:scaled_ci] = _fda_scaled_ci(fda_decision, be)
    end

    diagnostics = dfdict[:diagnostics] = _diagnostics(be, results, estimator, df)
    dfdict[:decision] = if rsabe in (:ema, :eeu)
        _abel_decision(be, df, diagnostics, dfdict[:scaled_ci], scaled_vars, alpha; regulator=uppercase(string(rsabe)))
    elseif rsabe == :fda
        fda_decision
    else
        _abe_decision(df, diagnostics; alpha=alpha)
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