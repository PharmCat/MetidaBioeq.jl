using GLM

function regression_2x2()
    data = DataFrame(
        Subj = categorical(repeat(1:4, inner=2)),
        Seq = repeat(["TR", "TR", "RT", "RT"], inner=2),
        Per = categorical(repeat([1, 2], 4)),
        Trt = ["T", "R", "T", "R", "R", "T", "R", "T"],
        Var = [1.0, 1.1, 1.4, 1.2, 1.3, 1.0, 1.6, 1.1],
    )
    data.logVar = log.(data.Var)
    return data
end

@testset "Critical data regressions" begin
    source = regression_2x2()
    original = deepcopy(source)

    be = bioequivalence(source, vars=:Var, subject=:Subj, formulation=:Trt,
        reference=:R, period=:Per, sequence=:Seq, logt=false, info=false)
    @test be.reference == "R"
    @test source == original

    noseq = select(source, Not(:Seq))
    be = bioequivalence(noseq, vars=:Var, subject=:Subj, formulation=:Trt,
        reference="R", period=:Per, autoseq=true, logt=false, info=false)
    @test be.sequence in propertynames(be.data)
    @test isfinite(result(estimate(be, estimator="glm", method="A")).GMR[1])

    named = (Subj=source.Subj, Seq=source.Seq, Per=source.Per, Trt=source.Trt, Var=source.Var)
    be = bioequivalence(named, vars=:Var, subject=:Subj, formulation=:Trt,
        reference="R", period=:Per, sequence=:Seq, logt=false, info=false)
    @test be.data isa DataFrame
    @test isfinite(result(estimate(be, estimator="glm", method="A")).GMR[1])

    @test_throws ArgumentError bioequivalence(source, vars=:Var, subject=:Subj,
        formulation=:Trt, reference="R", period=:Per, sequence=:Seq,
        stage=:Seq, logt=false, info=false)
    @test_throws ArgumentError estimate(be, alpha=0.0)
    @test_throws ArgumentError estimate(be, alpha=0.6)
    @test_throws ArgumentError estimate(be, rsabe=:unknown)

    estimated = estimate(be, estimator="glm", method="A")
    @test haskey(estimated.df, :diagnostics)
    @test haskey(estimated.df, :decision)
    @test all(isnan, MetidaBioeq._t_confidence_interval(0.0, 1.0, NaN, 0.05))
    @test all(isnan, MetidaBioeq._t_confidence_interval(0.0, 1.0, 0.0, 0.05))
end

@testset "Critical filtering regressions" begin
    inconsistent = DataFrame(
        Subj=categorical([1, 1, 2, 2]), Seq=["TR", "RT", "TR", "TR"],
        Per=categorical([1, 2, 1, 2]), Trt=["T", "R", "T", "R"],
        Var=[1.1, 1.2, 1.3, 1.4],
    )
    be = bioequivalence(inconsistent, vars=:Var, subject=:Subj, formulation=:Trt,
        period=:Per, sequence=:Seq, reference="R", dropincompletesubj=true,
        logt=false, info=false, warns=false)
    @test nrow(be.data) == 2
    @test be.subjects == [2]
    @test count(==(1), be.data.Subj) == 0

    parallel = DataFrame(Subj=[1, 2, 3, 4], Treat=["T", "T", "R", "R"],
        Var=allowmissing([1.0, 2.0, 1.1, 2.1]))
    parallel.Var[1] = missing
    for dropcheck in (true, false)
        be = bioequivalence(parallel, vars=:Var, subject=:Subj, formulation=:Treat,
            dropmissingsubj=true, dropcheck=dropcheck, logt=false, info=false)
        @test nrow(be.data) == 3
        @test !(1 in be.subjects)
    end

    repeated = regression_2x2()
    @test_throws ArgumentError bioequivalence(repeated, vars=:Var, subject=:Subj,
        formulation=:Trt, design="parallel", logt=false, info=false)
end

@testset "Subject within sequence regression" begin
    reused = DataFrame(
        Subj=categorical([1, 1, 2, 2, 1, 1, 2, 2]),
        Seq=["TR", "TR", "TR", "TR", "RT", "RT", "RT", "RT"],
        Per=categorical([1, 2, 1, 2, 1, 2, 1, 2]),
        Trt=["T", "R", "T", "R", "R", "T", "R", "T"],
        Var=[1.0, 1.1, 1.4, 1.2, 1.3, 1.0, 1.6, 1.1],
    )
    reused.logVar = log.(reused.Var)
    reused.Nested = categorical(string.(reused.Subj, "/", reused.Seq))
    be = bioequivalence(reused, vars=:logVar, subject=:Subj, formulation=:Trt,
        period=:Per, sequence=:Seq, reference="R", logt=true, info=false)
    current = result(estimate(be, estimator="glm", method="A"))
    nested = fit(LinearModel, @formula(logVar ~ Trt + Per + Seq + Nested), reused;
        contrasts=Dict(:Trt => DummyCoding(base="R")), dropcollinear=true)
    index = findfirst(x -> occursin("Trt", x), coefnames(nested))
    expected = confint(nested; level=0.90)[index, :]
    @test current.PE[1] ≈ coef(nested)[index]
    @test current.lnLCI[1] ≈ expected[1]
    @test current.lnUCI[1] ≈ expected[2]
end
