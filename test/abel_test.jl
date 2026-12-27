@testset "ABEL reference and decision" begin
    data = CSV.File(joinpath(path, "csv", "rds1.csv")) |> DataFrame
    transform!(data, :subject => categorical, renamecols=false)
    transform!(data, :period => categorical, renamecols=false)
    be = bioequivalence(data, vars=:PK, subject=:subject, formulation=:treatment,
        period=:period, sequence=:sequence, reference="R", seqcheck=false,
        dropcheck=false, logt=false, info=false)
    @test_throws ArgumentError estimate(be, estimator="mm", method="B", rsabe=:ema)

    ber = estimate(be, estimator="mm", method="B", rsabe=:ema,
        scaled_vars=:PK, endpoint_types=Dict(:PK => :cmax), supresswarn=true)
    scaled = ber.df[:scaled_ci]
    decision = ber.df[:decision]
    expected_lower = max(69.84, exp(-0.760 * sqrt(scaled.σ²[1])) * 100)
    expected_upper = min(143.19, exp(0.760 * sqrt(scaled.σ²[1])) * 100)
    @test scaled.CV[1] > 30
    @test decision.LowerLimit[1] ≈ expected_lower
    @test decision.UpperLimit[1] ≈ expected_upper
    @test decision.Scaling[1] == "scaled"
    expected = result(ber).LCI[1] >= expected_lower && result(ber).UCI[1] <= expected_upper &&
        result(ber).GMR[1] >= 80 && result(ber).GMR[1] <= 125
    @test decision.Decision[1] == (expected ? :pass : :fail)

    for regulator in (:ema, :eeu)
        prelogged = deepcopy(data)
        prelogged.logPK = log.(prelogged.PK)
        be_log = bioequivalence(prelogged, vars=:logPK, subject=:subject,
            formulation=:treatment, period=:period, sequence=:sequence,
            reference="R", seqcheck=false, dropcheck=false, logt=true, info=false)
        raw_result = estimate(be, estimator="mm", method="B", rsabe=regulator,
            scaled_vars=:PK, endpoint_types=Dict(:PK => :cmax), supresswarn=true)
        log_result = estimate(be_log, estimator="mm", method="B", rsabe=regulator,
            scaled_vars=:logPK, endpoint_types=Dict(:logPK => :cmax), supresswarn=true)
        @test raw_result.df[:decision].LowerLimit[1] ≈ log_result.df[:decision].LowerLimit[1]
        @test raw_result.df[:decision].UpperLimit[1] ≈ log_result.df[:decision].UpperLimit[1]
        @test raw_result.df[:decision].Decision[1] == log_result.df[:decision].Decision[1]
    end

    modified = deepcopy(result(ber))
    modified.GMR[1] = 126.0
    modified_decision = MetidaBioeq._abel_decision(be, modified, ber.df[:diagnostics],
        scaled, [:PK], 0.05)
    @test modified_decision.Decision[1] == :fail
    @test occursin("GMR", modified_decision.Reason[1])
end

@testset "ABEL unscaled and invalid designs" begin
    data = CSV.File(joinpath(path, "csv", "rds2.csv")) |> DataFrame
    transform!(data, :subject => categorical, renamecols=false)
    transform!(data, :period => categorical, renamecols=false)
    be = bioequivalence(data, vars=:PK, subject=:subject, formulation=:treatment,
        period=:period, sequence=:sequence, reference="R", seqcheck=false,
        dropcheck=false, logt=false, info=false)
    ber = estimate(be, estimator="mm", method="B", rsabe=:eeu,
        scaled_vars=:PK, endpoint_types=Dict(:PK => :cmax), supresswarn=true)
    @test ber.df[:scaled_ci].CV[1] < 30
    @test ber.df[:decision].Scaling[1] == "unscaled"
    @test ber.df[:decision].LowerLimit[1] == 80.0
    @test ber.df[:decision].UpperLimit[1] == 125.0

    invalid = CSV.File(joinpath(path, "csv", "rds3.csv")) |> DataFrame
    transform!(invalid, :subject => categorical, renamecols=false)
    transform!(invalid, :period => categorical, renamecols=false)
    be_invalid = bioequivalence(invalid, vars=:PK, subject=:subject, formulation=:treatment,
        period=:period, sequence=:sequence, reference="R", seqcheck=false,
        dropcheck=false, logt=false, info=false)
    @test_throws ArgumentError estimate(be_invalid, estimator="mm", method="B",
        rsabe=:ema, scaled_vars=:PK)
end


@testset "R03 ABEL endpoint separation" begin
    data = CSV.File(joinpath(path, "csv", "rds1.csv")) |> DataFrame
    data.AUC = copy(data.PK)
    for (subject, period) in unique(zip(data.subject, data.period))
        reference_rows = findall(data.subject .== subject .&& data.period .== period .&&
            data.treatment .== "R")
        data.AUC[reference_rows] .= 100.0
    end
    be = bioequivalence(data, vars=[:PK, :AUC], subject=:subject, formulation=:treatment,
        period=:period, sequence=:sequence, reference="R", seqcheck=false,
        dropcheck=false, logt=false, info=false, warns=false)
    endpoints = Dict(:PK => :cmax, :AUC => :auc)
    fitted = estimate(be, estimator="glm", method="A", rsabe=:ema,
        scaled_vars=:PK, endpoint_types=endpoints)

    @test fitted.df[:scaled_ci].Metric == ["log(PK)"]
    @test fitted.df[:decision].Criterion == ["ABEL_EMA", "ABE"]
    @test fitted.df[:decision].Scaling == ["scaled", "none"]
    @test isnan(fitted.df[:decision].SWR[2])
    @test fitted.df[:decision].LowerLimit[2] == 80.0
    @test fitted.df[:decision].UpperLimit[2] == 125.0
    @test fitted.df[:decision].EstimateSource == ["fitted_model", "fitted_model"]
    @test_throws ArgumentError estimate(be, estimator="glm", method="A", rsabe=:ema,
        scaled_vars=:AUC, endpoint_types=endpoints)
    @test_throws ArgumentError estimate(be, estimator="glm", method="A", rsabe=:ema,
        scaled_vars=:PK)
    @test_throws ArgumentError estimate(be, estimator="glm", method="A", rsabe=:ema,
        scaled_vars=:PK, endpoint_types=Dict(:PK => :cmax))

    base_result = result(fitted)[1:1, :]
    base_diagnostics = fitted.df[:diagnostics][1:1, :]
    scaled = fitted.df[:scaled_ci]
    for (cv, lower, upper) in ((30.0, 80.0, 125.0), (50.0, 69.84, 143.19))
        boundary = deepcopy(scaled)
        boundary.σ² .= log1p((cv / 100)^2)
        decision = MetidaBioeq._abel_decision(be, base_result, base_diagnostics,
            boundary, [:PK], 0.05)
        @test decision.LowerLimit[1] ≈ lower atol=1e-10
        @test decision.UpperLimit[1] ≈ upper atol=1e-10
    end
end
