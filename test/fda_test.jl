# Independent tests for FDA 2026 Appendix G (HVD) / Appendix F (NTID) criteria.
#
# Reference values are computed with plain linear algebra (OLS via QR) and
# Monte Carlo simulation, independently of the package implementation.

using MetidaBioeq
using Test, CSV, DataFrames, Random, Statistics
using Distributions: TDist, Chisq, FDist

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

# Build a Bioequivalence object directly (replicate-design test fixtures).
function make_be(df, var = :logVar; reference = "R", logt = true, design = "2X2X4")
    MetidaBioeq.Bioequivalence(
        [var], df, design, false,
        :Subject, :Period, :Formulation, :Sequence, nothing, reference,
        collect(unique(df.Subject)),
        sort!(collect(unique(df.Period))),
        sort!(collect(unique(df.Formulation))),
        collect(unique(df.Sequence)),
        logt, :Subject)
end

# Independent OLS: y ~ common intercept + sum-to-zero sequence effects.
function ref_lm(y, seqs)
    n   = length(y)
    lev = unique(seqs)
    k   = length(lev)
    X   = zeros(n, k)
    X[:, 1] .= 1.0
    for i = 1:n
        j = findfirst(==(seqs[i]), lev)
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
    (mean = beta[1], se = sqrt(mse * inv(X'X)[1, 1]), df = df, mse = mse)
end

# Subject-level contrasts straight from the data frame.
function ref_contrasts(df, formcol, ref, tform, logt)
    I  = Float64[]
    DR = Float64[]
    DT = Float64[]
    seqs = []
    for s in unique(df.Subject)
        d = df[df.Subject .== s, :]
        r = sort(d[d.Formulation .== ref, :], :Period)
        t = sort(d[d.Formulation .== tform, :], :Period)
        rv = logt ? r.logVar : log.(r.Var)
        tv = logt ? t.logVar : log.(t.Var)
        if size(t, 1) == 2
            push!(I, (tv[1] + tv[2]) / 2 - (rv[1] + rv[2]) / 2)
            push!(DT, tv[1] - tv[2])
        else
            push!(I, tv[1] - (rv[1] + rv[2]) / 2)
        end
        push!(DR, rv[1] - rv[2])
        push!(seqs, d.Sequence[1])
    end
    (I = I, DR = DR, DT = DT, seqs = seqs)
end

# Full independent recomputation of the whole criterion output.
function ref_criterion(df; ntid = false, reference = "R", tform = "T", logt = true)
    c  = ref_contrasts(df, :Formulation, reference, tform, logt)
    lmI  = ref_lm(c.I, c.seqs)
    lmDR = ref_lm(c.DR, c.seqs)
    est, se, dfI = lmI.mean, lmI.se, lmI.df
    tc  = quantile(TDist(dfI), 0.95)
    l90, u90 = est - tc * se, est + tc * se
    s2wr = lmDR.mse / 2
    swr  = sqrt(s2wr)
    sigma0 = ntid ? 0.10 : 0.25
    delta  = ntid ? 1.0 / 0.9 : 1.25
    theta  = (log(delta) / sigma0)^2
    x  = est^2 - se^2
    y  = -theta * s2wr
    bx = max(abs(l90), abs(u90))^2
    by = y * lmDR.df / quantile(Chisq(lmDR.df), 0.95)
    crit = x + y + sqrt((bx - x)^2 + (by - y)^2)
    gmr, lci, uci = exp(est) * 100, exp(l90) * 100, exp(u90) * 100
    abe = lci >= 80 && uci <= 125
    if ntid
        lmDT = ref_lm(c.DT, c.seqs)
        r = sqrt(lmDT.mse / 2 / s2wr)
        vup = r / sqrt(quantile(FDist(lmDT.df, lmDR.df), 0.05))
        pass = crit <= 0 && abe && vup <= 2.5
        (gmr = gmr, lci = lci, uci = uci, swr = swr, critical = crit,
         variability_upper = vup, pass = pass)
    elseif swr < 0.294
        (gmr = gmr, lci = lci, uci = uci, swr = swr, critical = crit,
         variability_upper = NaN, pass = abe)
    else
        (gmr = gmr, lci = lci, uci = uci, swr = swr, critical = crit,
         variability_upper = NaN, pass = crit <= 0 && 80 <= gmr <= 125)
    end
end

# Synthetic full-replicate (2x2x4, TRTR / RTRT) log-scale data.
function sim_full(rng, nsubj, pe, swr, swt)
    df = DataFrame(Subject = Int[], Period = Int[], Sequence = String[],
                   Formulation = String[], logVar = Float64[])
    for s = 1:nsubj
        seq = s % 2 == 0 ? "TRTR" : "RTRT"
        base = 2.0 + 0.1 * randn(rng)
        e = Dict(f => swf * randn(rng) for (f, swf) in
                 (("R", swr), ("T", swt), ("R2", swr), ("T2", swt)))
        r1 = base + e["R"]
        r2 = base + e["R2"]
        t1 = base + pe + e["T"]
        t2 = base + pe + e["T2"]
        vals = seq == "TRTR" ? [t1, r1, t2, r2] : [r1, t1, r2, t2]
        for p = 1:4
            push!(df, (s, p, seq, string(seq[p]), vals[p]))
        end
    end
    df
end

# Synthetic partial-replicate (2x2x3, TRR / RTR / RRT) log-scale data.
function sim_partial(rng, nsubj, pe, swr)
    seqs = ["TRR", "RTR", "RRT"]
    df = DataFrame(Subject = Int[], Period = Int[], Sequence = String[],
                   Formulation = String[], logVar = Float64[])
    for s = 1:nsubj
        seq = seqs[mod1(s, 3)]
        base = 2.0 + 0.1 * randn(rng)
        r = [base + swr * randn(rng) for _ = 1:2]
        t = [base + pe + swr * randn(rng)]
        vals = Dict{Char, Vector{Float64}}('R' => r, 'T' => t)
        for p = 1:3
            f = seq[p]
            push!(df, (s, p, seq, string(f), vals[f][count(==(f), seq[1:p])]))
        end
    end
    df
end

const CSVPATH = joinpath(dirname(pathof(MetidaBioeq)), "..", "test", "csv")

# ---------------------------------------------------------------------------
@testset "FDA sequence model: independent analytic intercept" begin
    balanced = MetidaBioeq._fda_lm([1.0, 1.0, 3.0, 3.0], ["A", "A", "B", "B"])
    @test balanced.mean ≈ 2.0
    @test balanced.se ≈ 0.0 atol=1e-12

    unbalanced = MetidaBioeq._fda_lm([1.0, 1.0, 1.0, 3.0], ["A", "A", "A", "B"])
    @test unbalanced.mean ≈ 2.0
    @test unbalanced.df == 2

    known = MetidaBioeq._fda_lm([1.0, 2.0, 3.0, 4.0], ["A", "A", "B", "B"])
    @test known.mean ≈ 2.5
    @test known.mse ≈ 0.5
    @test known.se ≈ sqrt(0.125)
end

@testset "fda_criterion: RDS full replicate, independent recomputation" begin
    df0 = CSV.File(joinpath(CSVPATH, "2x2x4rds1.csv")) |> DataFrame
    # complete subjects only (the file contains dropouts; those are covered below)
    complete = [s for s in unique(df0.Subject) if
        size(df0[(df0.Subject .== s) .&& .!ismissing.(df0.logVar), :], 1) == 4]
    df = df0[in.(df0.Subject, Ref(complete)) .&& .!ismissing.(df0.logVar), :]
    be  = make_be(df, :logVar; reference = "R")
    res = MetidaBioeq.fda_criterion(be, :logVar)
    ref = ref_criterion(df; reference = "R", tform = "T")

    @test res.metric == :logVar
    @test res.decision in (:pass, :fail)
    @test isapprox(res.gmr,  ref.gmr; rtol = 1e-8)
    @test isapprox(res.lci,  ref.lci; rtol = 1e-8)
    @test isapprox(res.uci,  ref.uci; rtol = 1e-8)
    @test isapprox(res.swr,  ref.swr; rtol = 1e-8)
    @test isapprox(res.critical_bound, ref.critical; rtol = 1e-8)
    @test (res.decision == :pass) == ref.pass
    if ref.swr < 0.294
        @test res.criterion == :abe
        @test res.scaling == :none
        @test res.lower_limit == 80.0 && res.upper_limit == 125.0
        @test (res.decision == :pass) == (res.lci >= 80 && res.uci <= 125)
    else
        @test res.criterion == :scaled
        @test res.scaling == :rsabe
        @test isapprox(res.lower_limit, 100 * exp(-log(1.25) / 0.25 * res.swr); rtol = 1e-10)
        @test isapprox(res.upper_limit, 100 * exp( log(1.25) / 0.25 * res.swr); rtol = 1e-10)
    end

    # raw (non-logged) variable with logt = false must match the log column
    be_raw  = make_be(df, :Var; reference = "R", logt = false)
    res_raw = MetidaBioeq.fda_criterion(be_raw, :Var)
    @test isapprox(res_raw.gmr, res.gmr; rtol = 1e-6)
    @test isapprox(res_raw.swr, res.swr; rtol = 1e-6)
    @test res_raw.decision == res.decision
end

@testset "fda_criterion: reference sign" begin
    df0  = CSV.File(joinpath(CSVPATH, "2x2x4rds1.csv")) |> DataFrame
    complete = [s for s in unique(df0.Subject) if
        size(df0[(df0.Subject .== s) .&& .!ismissing.(df0.logVar), :], 1) == 4]
    df = df0[in.(df0.Subject, Ref(complete)) .&& .!ismissing.(df0.logVar), :]
    resR = MetidaBioeq.fda_criterion(make_be(df, :logVar; reference = "R"), :logVar)
    resT = MetidaBioeq.fda_criterion(make_be(df, :logVar; reference = "T"), :logVar)
    # swapping the reference label inverts the log-scale contrast
    @test isapprox(resR.gmr * resT.gmr, 10000.0; rtol = 1e-6)
    @test isapprox(resR.lci  * resT.uci, 10000.0; rtol = 1e-6)
    # sWR on the swapped reference equals sWT of the original
    c  = ref_contrasts(df, :Formulation, "R", "T", true)
    swt = sqrt(ref_lm(c.DT, c.seqs).mse / 2)
    @test isapprox(resT.swr, swt; rtol = 1e-8)
end

@testset "fda_criterion: HVD scaled (Appendix G)" begin
    rng = Random.seed!(20261226)
    # highly variable reference (swr ~ 0.5 > 0.294), bioequivalent test
    df  = sim_full(rng, 24, 0.02, 0.5, 0.05)
    be  = make_be(df, :logVar; reference = "R")
    res = MetidaBioeq.fda_criterion(be, :logVar)
    ref = ref_criterion(df; reference = "R", tform = "T")
    @test res.swr > 0.294
    @test res.criterion == :scaled
    @test res.scaling == :rsabe
    @test (res.decision == :pass) == ref.pass
    @test res.decision == :pass
    @test res.critical_bound <= 0

    # same variability, GMR point estimate outside 80-125 -> fail
    df2  = sim_full(Random.seed!(7), 24, 0.28, 0.5, 0.05)
    res2 = MetidaBioeq.fda_criterion(make_be(df2, :logVar; reference = "R"), :logVar)
    @test res2.scaling == :rsabe
    @test res2.gmr > 125 || res2.gmr < 80
    @test res2.decision == :fail

    # low-variability reference -> unscaled ABE path, scaled limits not used
    df3  = sim_full(Random.seed!(8), 24, 0.02, 0.08, 0.08)
    res3 = MetidaBioeq.fda_criterion(make_be(df3, :logVar; reference = "R"), :logVar)
    @test res3.criterion == :abe
    @test res3.scaling == :none
    @test res3.lower_limit == 80.0 && res3.upper_limit == 125.0
    @test res3.decision == :pass
end

@testset "fda_criterion: partial replicate (2x2x3)" begin
    rng = Random.seed!(11)
    df  = sim_partial(rng, 18, 0.02, 0.4)
    be  = make_be(df, :logVar; reference = "R", design = "2X2X3")
    res = MetidaBioeq.fda_criterion(be, :logVar)
    ref = ref_criterion(df; reference = "R", tform = "T")
    @test isapprox(res.gmr, ref.gmr; rtol = 1e-8)
    @test isapprox(res.swr, ref.swr; rtol = 1e-8)
    @test (res.decision == :pass) == ref.pass
    # contrasts use T - (R1+R2)/2; verify one explicitly
    c = ref_contrasts(df, :Formulation, "R", "T", true)
    @test isapprox(c.I[1], ( begin
        d = df[df.Subject .== 1, :]
        t = d[d.Formulation .== "T", :logVar][1]
        r = d[d.Formulation .== "R", :logVar]
        t - (r[1] + r[2]) / 2 end); atol = 1e-12)

    # NTID is not supported for partial replicate
    resnt = MetidaBioeq.fda_criterion(be, :logVar; ntid = true)
    @test resnt.decision == :not_evaluable
    @test occursin("full replicate", resnt.reason)
end

@testset "fda_criterion: NTID (Appendix F), three conditions" begin
    # equal variances, no PE difference -> all three conditions pass
    df  = sim_full(Random.seed!(21), 60, 0.0, 0.08, 0.08)
    res = MetidaBioeq.fda_criterion(make_be(df, :logVar; reference = "R"), :logVar; ntid = true)
    ref = ref_criterion(df; ntid = true, reference = "R", tform = "T")
    @test res.scaling == :ntid
    @test res.criterion == :scaled
    @test isapprox(res.variability_upper, ref.variability_upper; rtol = 1e-8)
    @test isapprox(res.critical_bound, ref.critical; rtol = 1e-8)
    @test res.variability_upper <= 2.5
    @test res.decision == :pass && ref.pass
    # NTID scaled limits use sigma0 = 0.10
    @test isapprox(res.lower_limit, 100 * exp(-log(1 / 0.9) / 0.10 * res.swr); rtol = 1e-10)

    # condition 3 violated: sWT = 1.85 * sWR (upper bound > 2.5), while the
    # scaled bound and the CI still pass
    df2  = sim_full(Random.seed!(22), 48, 0.0, 0.08, 0.148)
    res2 = MetidaBioeq.fda_criterion(make_be(df2, :logVar; reference = "R"), :logVar; ntid = true)
    @test res2.critical_bound <= 0
    @test 80 <= res2.gmr <= 125
    @test res2.variability_upper > 2.5
    @test res2.decision == :fail

    # condition 2 violated: CI outside 80-125 (also breaks the scaled bound)
    df3  = sim_full(Random.seed!(23), 24, 0.35, 0.08, 0.08)
    res3 = MetidaBioeq.fda_criterion(make_be(df3, :logVar; reference = "R"), :logVar; ntid = true)
    @test res3.variability_upper <= 2.5
    @test !(res3.lci >= 80 && res3.uci <= 125)
    @test res3.decision == :fail
end

@testset "fda_criterion: NTID variability bound is the upper limit of a 90% CI" begin
    # For s2WT/s2WR ~ F(dfT, dfR) under normality, the bound
    # r / sqrt(F(0.05; dfT, dfR)) is the upper limit of the equal-tailed
    # 90% CI for sigmaWT/sigmaWR; coverage of the true ratio is 0.95.
    rng = Random.seed!(31)
    nsubj, dfT, dfR = 24, 22, 22
    nsim = 20000
    cov = 0
    for _ = 1:nsim
        dts = 0.16 .* randn(rng, nsubj)   # sigmaWT = 0.16
        drs = 0.08 .* randn(rng, nsubj)   # sigmaWR = 0.08, ratio = 2
        s2wt = var(dts) / 2
        s2wr = var(drs) / 2
        r    = sqrt(s2wt / s2wr)
        bound = r / sqrt(quantile(FDist(dfT, dfR), 0.05))
        cov += 2.0 <= bound ? 1 : 0
    end
    @test abs(cov / nsim - 0.95) < 0.01
end

@testset "FDA published Davit 2012 qualitative anchor" begin
    # Table II: SAS 9.2 calculations. Rounded published summaries do not provide
    # enough information for an exact Howe-bound reconstruction; only the sign
    # and published pass decision are used as an external anchor.
    # Only Drug A's three fully scaled examples are used. Drug B mixes ABE
    # fallback and scaling, and its rounded summary statistics do not reproduce
    # the published Howe bound; an exact comparison needs the original SAS run.
    rows = [
        (1.17, 93.91, 132.91, 0.5723, -0.2892, 43),
        (1.11, 94.64, 124.91, 0.3452, -0.1767, 43),
        (1.19, 100.47, 133.26, 0.3768, -0.1684, 43),
    ]
    for (ratio, lo, hi, swr, published_bound, n) in rows
        df = n - 3
        estimate = log(ratio)
        se = (log(hi / 100) - log(lo / 100)) / (2 * quantile(TDist(df), 0.95))
        bound = MetidaBioeq._howe_bound(estimate, se, df, swr^2, df, 0.25, 1.25)
        @test isfinite(bound)
        @test bound < 0
        @test published_bound < 0
        @test 0.80 <= ratio <= 1.25
    end
end

@testset "fda_criterion: invalid calls and incomplete data" begin
    df0 = CSV.File(joinpath(CSVPATH, "2x2x4rds1.csv")) |> DataFrame
    complete = [s for s in unique(df0.Subject) if
        size(df0[(df0.Subject .== s) .&& .!ismissing.(df0.logVar), :], 1) == 4]
    df = df0[in.(df0.Subject, Ref(complete)) .&& .!ismissing.(df0.logVar), :]
    be = make_be(df, :logVar; reference = "R")

    @test_throws ArgumentError MetidaBioeq.fda_criterion(be, :wrongvar)
    @test_throws Exception MetidaBioeq.fda_criterion(be, :logVar; ntid = 1)
    @test_throws ArgumentError MetidaBioeq.fda_criterion(make_be(df, :logVar; design = "parallel"), :logVar)

    # three formulations
    df3 = copy(df)
    Random.seed!(99)
    df3.Formulation = [f == "R" && rand() < 0.5 ? "R2" : f for f in df3.Formulation]
    be3 = make_be(df3, :logVar; design = "3X2X4")
    @test_throws ArgumentError MetidaBioeq.fda_criterion(be3, :logVar)

    # missing value in the response
    dfm = copy(df)
    dfm.logVar[1] = missing
    resm = MetidaBioeq.fda_criterion(make_be(dfm, :logVar), :logVar)
    @test resm.decision == :not_evaluable
    @test occursin("missing", resm.reason)

    # non-positive raw value with logt = false
    dfn = copy(df)
    dfn.Var[1] = 0.0
    resn = MetidaBioeq.fda_criterion(make_be(dfn, :Var; logt = false), :Var)
    @test resn.decision == :not_evaluable
    @test occursin("non-positive", resn.reason)

    # 2x2 crossover data (single T and R per subject) is not a replicate design
    df22 = CSV.File(joinpath(CSVPATH, "2x2rds1.csv")) |> DataFrame
    rename!(df22, :Subj => :Subject, :Seq => :Sequence, :Per => :Period, :Trt => :Formulation, :Var => :logVar)
    be22 = make_be(df22, :logVar; reference = "R", design = "2X2X2")
    res22 = MetidaBioeq.fda_criterion(be22, :logVar)
    @test res22.decision == :not_evaluable
    @test occursin("structure", res22.reason)
end


function collapse_repeats!(df, formulation)
    for subject in unique(df.Subject)
        rows = findall(df.Subject .== subject .&& df.Formulation .== formulation)
        df.logVar[rows] .= sum(df.logVar[rows]) / length(rows)
    end
    return df
end

@testset "R03 NTID zero and near-zero reference variance" begin
    zero_r = sim_full(Random.seed!(810), 24, 0.0, 0.08, 0.08)
    collapse_repeats!(zero_r, "R")
    result_r = MetidaBioeq.fda_criterion(make_be(zero_r, :logVar), :logVar; ntid=true)
    @test result_r.decision == :not_evaluable
    @test occursin("reference within-subject variance", result_r.reason)
    @test isnan(result_r.variability_upper)

    zero_both = sim_full(Random.seed!(811), 24, 0.0, 0.08, 0.08)
    collapse_repeats!(zero_both, "R")
    collapse_repeats!(zero_both, "T")
    result_both = MetidaBioeq.fda_criterion(make_be(zero_both, :logVar), :logVar; ntid=true)
    @test result_both.decision == :not_evaluable
    @test occursin("reference within-subject variance", result_both.reason)

    zero_t = sim_full(Random.seed!(812), 24, 0.0, 0.08, 0.08)
    collapse_repeats!(zero_t, "T")
    result_t = MetidaBioeq.fda_criterion(make_be(zero_t, :logVar), :logVar; ntid=true)
    @test result_t.decision in (:pass, :fail)
    @test result_t.variability_upper == 0.0

    near_zero = sim_full(Random.seed!(813), 24, 0.0, 0.08, 0.08)
    for subject in unique(near_zero.Subject)
        rows = findall(near_zero.Subject .== subject .&& near_zero.Formulation .== "R")
        sort!(rows, by=i -> near_zero.Period[i])
        near_zero.logVar[rows[2]] = near_zero.logVar[rows[1]] + 1e-10
    end
    result_near = MetidaBioeq.fda_criterion(make_be(near_zero, :logVar), :logVar; ntid=true)
    @test result_near.swr > 0
    @test isfinite(result_near.variability_upper)
    @test result_near.variability_upper > 2.5
    @test result_near.decision == :fail
end
