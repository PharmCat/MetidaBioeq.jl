#=
Locate the fitted coefficient for test versus the selected reference formulation.
This avoids assuming that the contrast is always the second model coefficient.
The sign follows the test/comparator contrast used by ICH M13A, Section 2.2.3.1.
https://database.ich.org/sites/default/files/ICH_M13A_Step4_Final_Guideline_2024_0723.pdf
=#
function _formulation_index(model, be)
    test = first(filter(!=(be.reference), be.formulations))
    names = string.(coefnames(model))
    index = findfirst(names) do name
        occursin(string(be.formulation), name) && occursin(string(test), name)
    end
    isnothing(index) && throw(ArgumentError("Test/reference formulation coefficient was not found"))
    return index
end

#=
Return the non-missing response mask and reject invalid values before fitting.
Raw responses must be finite and positive before natural-log transformation;
prelogged responses must be finite. Missing observations remain visible in diagnostics.
Regulatory basis: ICH M13A, Sections 2.2.1 and 2.2.3.1.
https://database.ich.org/sites/default/files/ICH_M13A_Step4_Final_Guideline_2024_0723.pdf
=#
function _response_mask(be, var)
    values = getcol(be.data, var)
    nonmissing = .!ismissing.(values)
    valid = if be.logt
        map(x -> !ismissing(x) && x isa Real && isfinite(x), values)
    else
        map(x -> !ismissing(x) && x isa Real && isfinite(x) && x > 0, values)
    end
    bad = findall(nonmissing .& .!valid)
    isempty(bad) || throw(DomainError(var, "Responses must be finite; raw responses must be positive before log-transformation"))
    return nonmissing
end

function _t_confidence_interval(pe, se, df, alpha)
    if !isfinite(df) || df <= 0 || !isfinite(se) || se < 0
        return (NaN, NaN)
    end
    critical = quantile(TDist(df), 1 - alpha)
    return (pe - se * critical, pe + se * critical)
end

#=
Build per-response diagnostics: data usage, rank, DF method, convergence, and boundary state.
The resulting status controls whether a criterion is evaluable; numerical output alone
is insufficient when the prespecified model is rank deficient or has not converged.
Regulatory basis: ICH M13A, Section 2.2.3.1; FDA May 2026, Appendix E.
https://www.fda.gov/media/163638/download
=#
function _diagnostics(be, results, estimator, resultdf)
    output = DataFrame(Metric=String[], Observations=Int[], Used=Int[], Subjects=Int[],
        Rank=Int[], Estimator=String[], DFMethod=String[], Convergence=String[],
        Boundary=Bool[], Status=String[], Reason=String[])
    for (index, var) in enumerate(be.vars)
        mask = _response_mask(be, var)
        model = results[index]
        used = count(mask)
        subjects = length(unique(getcol(be.data, be.subject)[mask]))
        rankx = estimator == "glm" ? rank(model.mm.m) : estimator == "mm" ? rank(model.X) : model.rankx
        dfmethod = estimator == "glm" ? "residual" : estimator == "mm" ? "rankXZ" : "Satterthwaite"
        convergence = "not_applicable"
        boundary = false
        reason = ""
        if estimator == "met"
            converged = Metida.Optim.converged(model.result.optim)
            convergence = converged ? "converged" : "not_converged"
            if !converged
                reason = "Optimizer did not converge"
            elseif !model.result.ipd
                reason = "Hessian is not positive definite"
            end
        elseif estimator == "mm"
            code = model.optsum.returnvalue
            convergence = code in (:SUCCESS, :FTOL_REACHED, :XTOL_REACHED, :CONVERGED) ? "converged" : string(code)
            boundary = MixedModels.issingular(model)
            if convergence != "converged"
                reason = "Optimizer return code: $code"
            elseif boundary
                reason = "Singular/boundary mixed-model fit"
            end
        end
        row = resultdf[index, :]
        valid = used > 0 && subjects > 0 && rankx > 0 && row.DF > 0 && row.SE >= 0 &&
            all(isfinite, (row.PE, row.SE, row.DF, row.lnLCI, row.lnUCI))
        if !valid
            reason = "Non-finite or unavailable estimate/DF/CI"
        end
        status = valid && isempty(reason) ? "estimated" : "not_evaluable"
        push!(output, (string(var), nrow(be.data), used, subjects, rankx, estimator,
            dfmethod, convergence, boundary, status, reason))
    end
    return output
end

#=
Evaluate conventional average bioequivalence using the 90% CI at alpha=0.05.
The CI is the interval form of two one-sided tests at 5%; acceptance is 80-125%.
Regulatory basis: ICH M13A, Sections 2.2.3.1 and 2.2.4.
Scientific basis: Schuirmann (1987), https://doi.org/10.1007/BF01068419 
(https://pubmed.ncbi.nlm.nih.gov/3450848/).
=#
function _abe_decision(resultdf, diagnostics; alpha=0.05)
    output = DataFrame(Metric=String[], Criterion=String[], GMR=Float64[], LCI=Float64[],
        UCI=Float64[], LowerLimit=Float64[], UpperLimit=Float64[], Scaling=String[],
        SWR=Float64[], CriticalBound=Float64[], VariabilityUpper=Float64[],
        Decision=Symbol[], Reason=String[])
    for index in 1:nrow(resultdf)
        row = resultdf[index, :]
        diagnostic = diagnostics[index, :]
        if diagnostic.Status != "estimated"
            decision = :not_evaluable
            reason = diagnostic.Reason
        elseif !isapprox(alpha, 0.05)
            decision = :not_evaluable
            reason = "Regulatory ABE decision is defined here only for alpha=0.05"
        elseif isfinite(row.LCI) && isfinite(row.UCI)
            pass = row.LCI >= 80.0 && row.UCI <= 125.0
            decision = pass ? :pass : :fail
            reason = pass ? "90% CI is within 80.00-125.00%" : "90% CI is outside 80.00-125.00%"
        else
            decision = :not_evaluable
            reason = "Non-finite confidence interval"
        end
        push!(output, (row.Metric, "ABE", row.GMR, row.LCI, row.UCI, 80.0, 125.0,
            "none", NaN, NaN, NaN, decision, reason))
    end
    return output
end
