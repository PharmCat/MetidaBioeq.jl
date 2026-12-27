#
# FDA Appendix G (HVD, reference-scaled average bioequivalence) and
# FDA Appendix F (NTID, reference-scaled average bioequivalence with
# variability comparison) criteria for replicate designs.
#
# Supported data structures:
#   * full replicate 2x2x4 (TRTR / RTRT): both T and R measured twice;
#   * partial replicate 2x2x3 (TRR / RTR / RRT): T once, R twice (HVD only).
#
# FDA 2026: statistical approaches for demonstrating bioequivalence
# of highly variable drugs (Appendix G) and narrow therapeutic index
# drugs (Appendix F).

# OLS with an intercept (common mean) and sum-to-zero sequence effects.
# Only the intercept (overall mean) and its standard error are used,
# so the result does not depend on contrast coding.
function _fda_lm(y::AbstractVector{<:Real}, seqv)
    n  = length(y)
    lev = unique(seqv)
    k  = length(lev)
    n > k || throw(ArgumentError("Not enough observations ($(n)) for sequence model with $(k) sequences."))
    X = zeros(n, k)
    X[:, 1] .= 1.0
    for i = 1:n
        j = findfirst(==(seqv[i]), lev)
        if j < k
            X[i, j + 1] = 1.0
        else
            X[i, 2:k] .= -1.0
        end
    end
    beta = X \ collect(Float64, y)
    r    = collect(Float64, y) .- X * beta
    df   = n - k
    mse  = sum(abs2, r) / df
    covb = mse * inv(X'X)
    (mean = beta[1], se = sqrt(covb[1, 1]), df = df, mse = mse)
end

const _FDA_HVD_SIGMA0  = 0.25
const _FDA_HVD_DELTA   = 1.25
const _FDA_HVD_SWR_CUT = 0.294
const _FDA_NTID_SIGMA0 = 0.10
const _FDA_NTID_DELTA  = 1.0 / 0.9

function _howe_bound(est, se, dfI, s2wr, dfD, sigma0, delta)
    theta = (log(delta) / sigma0)^2
    critical_t = quantile(TDist(dfI), 0.95)
    lower = est - critical_t * se
    upper = est + critical_t * se
    x = est^2 - se^2
    y = -theta * s2wr
    boundx = max(abs(lower), abs(upper))^2
    boundy = y * dfD / quantile(Chisq(dfD), 0.95)
    return x + y + sqrt((boundx - x)^2 + (boundy - y)^2)
end

#=
Compute the FDA HVD or NTID criterion from subject-level replicate contrasts.
Regulatory basis: FDA Statistical Approaches to Establishing Bioequivalence
(May 2026), Appendix G for HVD and Appendix F for NTID.
https://www.fda.gov/media/163638/download
=#
"""
    fda_criterion(be::Bioequivalence, var::Symbol; ntid::Bool = false)

FDA 2026 Appendix F / G criterion for replicate-design bioequivalence data.

Returns a NamedTuple with fields:
`metric, criterion, gmr, lci, uci, swr, critical_bound, variability_upper,
lower_limit, upper_limit, scaling, decision, reason`.

* `criterion` — `:abe` (ordinary average bioequivalence, 80–125 %) or
  `:scaled` (reference-scaled ABE, Howe's approximation);
* `gmr`, `lci`, `uci` — point estimate and 90 % CI of the geometric mean
  ratio in percent;
* `swr` — within-subject standard deviation of the reference formulation
  on the log scale (``s_{WR} = \\sqrt{\\mathrm{Var}(D_R)/2}``);
* `critical_bound` — upper 95 % confidence bound of
  ``PE^2 - SE^2 - \\theta s^2_{WR}`` (Howe); scaled ABE requires
  `critical_bound <= 0`;
* `variability_upper` — upper 90 % confidence bound of ``s_{WT}/s_{WR}``
  (NTID only, must be <= 2.5; `NaN` otherwise);
* `lower_limit`, `upper_limit` — acceptance limits in percent
  (80/125 for unscaled; reference-scaled otherwise);
* `scaling` — `:none`, `:rsabe` (HVD) or `:ntid`;
* `decision` — `:pass`, `:fail` or `:not_evaluable`;
* `reason` — human readable explanation of the decision.

HVD (Appendix G): full replicate TRTR/RTRT (2x2x4) or partial replicate
TRR/RTR/RRT (2x2x3). Other sequence sets return `:not_evaluable`.
If `swr < 0.294` ordinary ABE is applied, otherwise reference-scaled ABE
with `σ₀ = 0.25`, `δ = 1.25`; the scaled decision additionally requires
the GMR point estimate within 80–125 %.

NTID (Appendix F): full replicate TRTR/RTRT only. Three simultaneous conditions:
scaled ABE (`σ₀ = 0.10`, `δ = 1/0.9`, Howe bound <= 0), ordinary 90 % CI
within 80–125 %, and upper 90 % bound of `s_WT/s_WR <= 2.5`. A zero or non-finite
reference within-subject variance makes the NTID decision `:not_evaluable`.

Incomplete or unsupported data produce `decision = :not_evaluable` with a
`reason` instead of throwing, where this is an expected data state;
structurally invalid calls throw `ArgumentError`.
"""
function fda_criterion(be::Bioequivalence, var::Symbol; ntid::Bool = false)

    var in be.vars || throw(ArgumentError("Variable :$var not found in be.vars $(be.vars)."))
    be.design == "parallel" && throw(ArgumentError("FDA Appendix F/G criteria require a replicate (crossover) design, got design \"parallel\"."))
    !isnothing(be.period)   || throw(ArgumentError("FDA Appendix F/G criteria require a period column."))
    !isnothing(be.sequence) || throw(ArgumentError("FDA Appendix F/G criteria require a sequence column."))
    length(be.formulations) == 2 || throw(ArgumentError("FDA Appendix F/G criteria require exactly 2 formulations, got $(length(be.formulations))."))
    be.reference in be.formulations || throw(ArgumentError("Reference formulation \"$(be.reference)\" not found in formulations $(be.formulations)."))

    notev(reason) = (
        metric = var, criterion = :none, gmr = NaN, lci = NaN, uci = NaN,
        swr = NaN, critical_bound = NaN, variability_upper = NaN,
        lower_limit = NaN, upper_limit = NaN, scaling = :none,
        decision = :not_evaluable, reason = reason)

    # ---- assemble subject-level intra-subject contrasts ----
    percol  = Tables.getcolumn(be.data, be.period)
    formcol = Tables.getcolumn(be.data, be.formulation)
    seqcol  = Tables.getcolumn(be.data, be.sequence)
    valcol  = Tables.getcolumn(be.data, var)
    keys    = _subject_keys(be)

    tform = first(f for f in be.formulations if f != be.reference)

    grouped = Dict{Any, Vector{Tuple{Any, Any, Float64}}}()
    nobs = length(valcol)
    for i = 1:nobs
        v = valcol[i]
        if ismissing(v)
            return notev("Variable :$var contains missing value(s); FDA analysis requires complete replicate profiles.")
        end
        if !be.logt
            v <= 0 && return notev("Variable :$var contains non-positive value(s); cannot apply natural logarithm (logt = false).")
            v = log(v)
        end
        isfinite(v) || return notev("Variable :$var contains non-finite value(s).")
        key = keys[i]
        if !haskey(grouped, key)
            grouped[key] = Tuple{Any, Any, Float64}[]
        end
        push!(grouped[key], (percol[i], formcol[i], v))
    end

    Iv  = Float64[]
    DRv = Float64[]
    DTv = Float64[]
    seqv = Vector{eltype(seqcol)}()
    profiles = String[]
    full = nothing
    for key in unique(keys)
        obs = grouped[key]
        ordered = sort(obs, by = x -> x[1])
        push!(profiles, join(x[2] == be.reference ? "R" : "T" for x in ordered))
        r = [x for x in ordered if x[2] == be.reference]
        t = [x for x in ordered if x[2] == tform]
        nt, nr = length(t), length(r)
        if nt == 2 && nr == 2
            push!(Iv,  (t[1][3] + t[2][3]) / 2 - (r[1][3] + r[2][3]) / 2)
            push!(DTv, t[1][3] - t[2][3])
            push!(DRv, r[1][3] - r[2][3])
            subjfull = true
        elseif nt == 1 && nr == 2
            push!(Iv,  t[1][3] - (r[1][3] + r[2][3]) / 2)
            push!(DRv, r[1][3] - r[2][3])
            subjfull = false
        else
            return notev("Subject-within-sequence \"$key\" has unsupported formulation structure (T: $nt, R: $nr); " *
                "full replicate (2,2) or partial replicate (1,2) required.")
        end
        if isnothing(full)
            full = subjfull
        elseif full != subjfull
            return notev("Mixed subject structures (full and partial replicate) in one dataset are not supported.")
        end
        push!(seqv, key[1])
    end

    isnothing(full) && return notev("No subject-level replicate contrasts are available.")
    expected = full ? Set(["TRTR", "RTRT"]) : Set(["TRR", "RTR", "RRT"])
    Set(profiles) == expected || return notev(
        "Unsupported FDA replicate sequences $(sort!(unique(profiles))); " *
        (full ? "Appendix G/F requires TRTR/RTRT." : "Appendix G requires TRR/RTR/RRT."))

    if ntid && !full
        return notev("NTID (FDA Appendix F) criterion requires a full replicate design (2x2x4); partial replicate data is not supported.")
    end

    # ---- linear models with a common (intercept) mean ----
    length(Iv) > length(unique(seqv)) || return notev("Not enough observations ($(length(Iv))) to fit sequence models ($(length(unique(seqv))) sequences).")
    lmI  = _fda_lm(Iv, seqv)
    lmDR = _fda_lm(DRv, seqv)

    est  = lmI.mean
    se   = lmI.se
    dfI  = lmI.df
    tcrit = quantile(TDist(dfI), 0.95)
    lci90 = est - tcrit * se
    uci90 = est + tcrit * se

    gmr = exp(est) * 100
    lci = exp(lci90) * 100
    uci = exp(uci90) * 100

    dfD  = lmDR.df
    s2dr = lmDR.mse
    s2wr = s2dr / 2
    swr  = sqrt(s2wr)

    # ---- Howe's approximation ----
    sigma0 = ntid ? _FDA_NTID_SIGMA0 : _FDA_HVD_SIGMA0
    delta  = ntid ? _FDA_NTID_DELTA  : _FDA_HVD_DELTA
    critical = _howe_bound(est, se, dfI, s2wr, dfD, sigma0, delta)

    abe_ok = lci >= 80.0 && uci <= 125.0

    if ntid
        # ---- NTID (Appendix F): three conditions ----
        isfinite(s2wr) && s2wr > 0 || return notev(
            "NTID variability comparison is not evaluable because the reference within-subject variance is zero or non-finite.")
        lmDT = _fda_lm(DTv, seqv)
        dfT  = lmDT.df
        s2wt = lmDT.mse / 2
        isfinite(s2wt) && s2wt >= 0 || return notev(
            "NTID variability comparison is not evaluable because the test within-subject variance is non-finite.")
        r    = sqrt(s2wt / s2wr)
        variability_upper = r / sqrt(quantile(FDist(dfT, dfD), 0.05))

        lo = 100 * exp(-log(delta) / sigma0 * swr)
        hi = 100 * exp( log(delta) / sigma0 * swr)

        cond1 = critical <= 0
        cond2 = abe_ok
        cond3 = variability_upper <= 2.5
        pass  = cond1 && cond2 && cond3
        reason = "NTID (Appendix F): Howe bound $(round(critical, digits = 6)) <= 0: $cond1; " *
                 "90% CI within 80-125: $cond2; upper 90% bound of sWT/sWR = " *
                 "$(round(variability_upper, digits = 4)) <= 2.5: $cond3."
        return (
            metric = var, criterion = :scaled, gmr = gmr, lci = lci, uci = uci,
            swr = swr, critical_bound = critical, variability_upper = variability_upper,
            lower_limit = lo, upper_limit = hi, scaling = :ntid,
            decision = pass ? :pass : :fail, reason = reason)
    end

    # ---- HVD (Appendix G) ----
    if swr < _FDA_HVD_SWR_CUT
        pass = abe_ok
        return (
            metric = var, criterion = :abe, gmr = gmr, lci = lci, uci = uci,
            swr = swr, critical_bound = critical, variability_upper = NaN,
            lower_limit = 80.0, upper_limit = 125.0, scaling = :none,
            decision = pass ? :pass : :fail,
            reason = "sWR = $(round(swr, digits = 4)) < 0.294; ordinary ABE applied, " *
                     "90% CI within 80-125 %: $abe_ok.")
    end

    lo = 100 * exp(-log(delta) / sigma0 * swr)
    hi = 100 * exp( log(delta) / sigma0 * swr)
    pe_ok  = 80.0 <= gmr <= 125.0
    crit_ok = critical <= 0
    pass = crit_ok && pe_ok
    return (
        metric = var, criterion = :scaled, gmr = gmr, lci = lci, uci = uci,
        swr = swr, critical_bound = critical, variability_upper = NaN,
        lower_limit = lo, upper_limit = hi, scaling = :rsabe,
        decision = pass ? :pass : :fail,
        reason = "sWR = $(round(swr, digits = 4)) >= 0.294; reference-scaled ABE (Appendix G), " *
                 "Howe bound $(round(critical, digits = 6)) <= 0: $crit_ok; " *
                 "GMR point estimate within 80-125 %: $pe_ok.")
end


#=
Convert FDA criterion results for every response into the common decision table.
The HVD and NTID methods preserve Howe, ABE, GMR, and variability components.
Regulatory basis: FDA May 2026, Appendices F and G.
https://www.fda.gov/media/163638/download
=#
function _fda_decision(be, alpha)
    output = _decision_dataframe()
    for var in be.vars
        result = fda_criterion(be, var; ntid=false)
        if !isapprox(alpha, 0.05)
            result = merge(result, (decision=:not_evaluable,
                reason="FDA criteria require alpha=0.05"))
        end
        if result.scaling != :ntid && length(unique(_subject_keys(be))) < 24
            result = merge(result, (reason=result.reason * " FDA recommends at least 24 subjects for HVD RSABE.",))
        end
        criterion = result.scaling == :ntid ? "FDA_NTID" : "FDA_RSABE"
        push!(output, (string(var), criterion, result.gmr, result.lci, result.uci,
            result.lower_limit, result.upper_limit, string(result.scaling), result.swr,
            result.critical_bound, result.variability_upper, result.decision, result.reason,
            "fda_subject_contrasts", "sequence_ols_residual"))
    end
    return output
end

function _fda_decision(be, alpha, ntid::Bool)
    ntid || return _fda_decision(be, alpha)
    output = _decision_dataframe()
    for var in be.vars
        result = fda_criterion(be, var; ntid=true)
        if !isapprox(alpha, 0.05)
            result = merge(result, (decision=:not_evaluable,
                reason="FDA criteria require alpha=0.05"))
        end
        push!(output, (string(var), "FDA_NTID", result.gmr, result.lci, result.uci,
            result.lower_limit, result.upper_limit, string(result.scaling), result.swr,
            result.critical_bound, result.variability_upper, result.decision, result.reason,
            "fda_subject_contrasts", "sequence_ols_residual"))
    end
    return output
end

#=
Derive auxiliary implied acceptance limits from the FDA estimate of sWR.
These limits are components of the decision, not a standalone FDA RSABE/NTID result.
Regulatory basis: FDA May 2026, Appendices F and G.
https://www.fda.gov/media/163638/download
=#
function _fda_scaled_ci(decisiondf, be)
    output = DataFrame(Metric=String[], Reference=String[], σ²=Float64[], CV=Float64[],
        Method=String[], LCIL=Float64[], UCIL=Float64[])
    for row in eachrow(decisiondf)
        variance = row.SWR^2
        cv = isfinite(variance) ? cvfromvar(variance) * 100 : NaN
        push!(output, (row.Metric, string(be.reference), variance, cv,
            row.Scaling == "ntid" ? "fda_ntid" : row.Scaling == "rsabe" ? "fda_rsabe" : "fda_abe",
            isfinite(row.LowerLimit) ? round(row.LowerLimit, digits=2) : NaN,
            isfinite(row.UpperLimit) ? round(row.UpperLimit, digits=2) : NaN))
    end
    return output
end
