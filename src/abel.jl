#=
Check the two-formulation, 3-/4-period replicate structure required for ABEL.
Every sequence must contain at least two reference administrations so that sWR
can be estimated. Scaling permission for individual responses is checked separately.
Regulatory basis: EMA Rev.1, Section 4.1.10; EAEU Decision No. 85, items 105-110.
https://www.ema.europa.eu/en/documents/scientific-guideline/guideline-investigation-bioequivalence-rev1_en.pdf
https://docs.eaeunion.org/docs/ru-ru/01411942/cncd_21112016_85
=#
function _check_abel_design(be)
    be.design == "parallel" && throw(ArgumentError("ABEL requires a replicate crossover design"))
    length(be.formulations) == 2 || throw(ArgumentError("ABEL requires exactly two formulations"))
    length(be.periods) in (3, 4) || throw(ArgumentError("ABEL requires a 3- or 4-period design"))
    for sequence in be.sequences
        length(findall(string(be.reference), string(sequence))) >= 2 ||
            throw(ArgumentError("ABEL requires at least two reference administrations in every sequence"))
    end
    return nothing
end

function _reference_variability(be)
    models = if be.logt
        [FormulaTerm(term(var), term(be.period) + term(be.sequence) + term(be.nested_subject)) for var in be.vars]
    else
        [FormulaTerm(functional_term(log, var),
            term(be.period) + term(be.sequence) + term(be.nested_subject)) for var in be.vars]
    end
    reference_data = filter(be.formulation => x -> x == be.reference, be.data)
    fits = [fit(LinearModel, model, reference_data; dropcollinear=true) for model in models]
    output = DataFrame(Metric=String[], Reference=String[], σ²=Float64[], CV=Float64[],
        Method=String[], LCIL=Float64[], UCIL=Float64[])
    for fitresult in fits
        variance = GLM.dispersion(fitresult.model, true)
        dof_residual(fitresult) > 0 || throw(ArgumentError("Reference model has no residual degrees of freedom"))
        isfinite(variance) && variance > 0 || throw(ArgumentError("Reference within-subject variance is not positive and finite"))
        cv = cvfromvar(variance) * 100
        push!(output, (string(coefnames(fitresult.mf.f.lhs)), string(be.reference), variance, cv,
            "reference_glm", NaN, NaN))
    end
    return output
end

#=
Evaluate EMA/EEU ABEL using reference-only sWR, exact scaled limits, and model CI.
When CVwR > 30%, limits use k=0.760 with the 69.84-143.19% cap; the GMR must also
remain within 80-125%. Responses outside scaled_vars remain under ordinary ABE.
Regulatory basis: EMA Rev.1, Section 4.1.10, and Annex I; EAEU No. 85, items 105-110.
https://www.ema.europa.eu/en/documents/other/31-annex-i-statistical-analysis-methods-compatible-ema-bioequivalence-guideline_en.pdf
https://docs.eaeunion.org/docs/ru-ru/01411942/cncd_21112016_85
=#
function _abel_decision(be, resultdf, diagnostics, scaled_df, scaled_vars, alpha; regulator="EMA")
    output = DataFrame(Metric=String[], Criterion=String[], GMR=Float64[], LCI=Float64[],
        UCI=Float64[], LowerLimit=Float64[], UpperLimit=Float64[], Scaling=String[],
        SWR=Float64[], CriticalBound=Float64[], VariabilityUpper=Float64[],
        Decision=Symbol[], Reason=String[])
    for index in 1:nrow(resultdf)
        row = resultdf[index, :]
        diagnostic = diagnostics[index, :]
        if !(be.vars[index] in scaled_vars)
            push!(output, (row.Metric, "ABE", row.GMR, row.LCI, row.UCI, 80.0, 125.0,
                "none", sqrt(scaled_df[index, :].σ²), NaN, NaN,
                diagnostic.Status == "estimated" && isapprox(alpha, 0.05) ?
                (row.LCI >= 80 && row.UCI <= 125 ? :pass : :fail) : :not_evaluable,
                !isapprox(alpha, 0.05) ? "ABEL decision requires alpha=0.05" :
                diagnostic.Status == "estimated" ? "Unscaled ABE criterion" : diagnostic.Reason))
            continue
        end

        scaled = scaled_df[index, :]
        variance = scaled.σ²
        cv = cvfromvar(variance) * 100
        scaled_allowed = cv > 30
        lower = scaled_allowed ? max(69.84, exp(-0.760 * sqrt(variance)) * 100) : 80.0
        upper = scaled_allowed ? min(143.19, exp(0.760 * sqrt(variance)) * 100) : 125.0
        reasons = String[]
        row.LCI >= lower || push!(reasons, "LCI below acceptance limit")
        row.UCI <= upper || push!(reasons, "UCI above acceptance limit")
        80 <= row.GMR <= 125 || push!(reasons, "GMR outside 80.00-125.00%")
        if diagnostic.Status != "estimated"
            decision = :not_evaluable
            pushfirst!(reasons, diagnostic.Reason)
        elseif !isapprox(alpha, 0.05)
            decision = :not_evaluable
            pushfirst!(reasons, "ABEL decision requires alpha=0.05")
        elseif !isfinite(lower) || !isfinite(upper) || !isfinite(row.LCI) || !isfinite(row.UCI)
            decision = :not_evaluable
            pushfirst!(reasons, "Non-finite limits or confidence interval")
        else
            decision = isempty(reasons) ? :pass : :fail
        end
        push!(output, (row.Metric, "ABEL_" * regulator, row.GMR, row.LCI, row.UCI, lower, upper,
            scaled_allowed ? "scaled" : "unscaled", sqrt(variance), NaN, NaN, decision,
            isempty(reasons) ? "CI and GMR satisfy ABEL criteria" : join(reasons, "; ")))
    end
    return output
end
