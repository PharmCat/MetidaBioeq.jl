function r03_be(data; vars=:PK, reference="R", kwargs...)
    return bioequivalence(data; vars=vars, subject=:subject, formulation=:treatment,
        period=:period, sequence=:sequence, reference=reference, logt=false,
        seqcheck=false, dropcheck=false, info=false, warns=false, kwargs...)
end

function r03_local_ids(data)
    output = copy(data)
    ids = Vector{Int}(undef, nrow(output))
    for sequence in unique(output.sequence)
        sequence_mask = output.sequence .== sequence
        for (index, subject) in enumerate(unique(output.subject[sequence_mask]))
            ids[sequence_mask .&& output.subject .== subject] .= index
        end
    end
    output.subject = ids
    return output
end

@testset "R03 numeric period and model identity" begin
    source = CSV.File(joinpath(path, "csv", "rds30.csv")) |> DataFrame
    numeric = r03_be(source)
    factored_source = copy(source)
    factored_source.period = categorical(factored_source.period)
    factored = r03_be(factored_source)

    numeric_fit = estimate(numeric; method="A", estimator="auto")
    factor_fit = estimate(factored; method="A", estimator="glm")
    numeric_result = result(numeric_fit)
    factor_result = result(factor_fit)

    @test numeric_fit.method == "A"
    @test numeric_fit.estimator == "glm"
    @test numeric_fit.df[:model].RequestedMethod[1] == "A"
    @test numeric_fit.df[:model].RequestedEstimator[1] == "auto"
    @test numeric_fit.df[:model].EffectiveMethod[1] == "A"
    @test numeric_fit.df[:model].EffectiveEstimator[1] == "glm"
    @test numeric_result.GMR[1] ≈ 92.73371 atol=5e-6
    @test numeric_result.LCI[1] ≈ 79.60345 atol=5e-6
    @test numeric_result.UCI[1] ≈ 108.02976 atol=5e-6
    @test numeric_fit.df[:decision].Decision[1] == :fail
    @test numeric_result.PE[1] ≈ factor_result.PE[1] atol=1e-12
    @test numeric_result.SE[1] ≈ factor_result.SE[1] atol=1e-12
    @test numeric_result.LCI[1] ≈ factor_result.LCI[1] atol=1e-12
    @test numeric_result.UCI[1] ≈ factor_result.UCI[1] atol=1e-12

    replicate = r03_be(CSV.File(joinpath(path, "csv", "rds1.csv")) |> DataFrame)
    @test estimate(replicate; method="A").estimator == "glm"
    @test_throws ArgumentError estimate(replicate; method="A", estimator="mm")
    @test_throws ArgumentError estimate(replicate; method="B", estimator="glm")
    @test_throws ArgumentError estimate(replicate; method="C", estimator="mm")
    @test_throws ArgumentError estimate(replicate; method="P")

    dropout_source = CSV.File(joinpath(path, "csv", "2x2rds1.csv")) |> DataFrame
    rename!(dropout_source, :Subj => :subject, :Seq => :sequence, :Per => :period,
        :Trt => :treatment, :Var => :PK)
    dropout_source = allowmissing(dropout_source, :PK)
    dropout_source.PK[1] = missing
    dropout = r03_be(dropout_source)
    dropout_fit = estimate(dropout)
    @test dropout_fit.method == "A"
    @test dropout_fit.estimator == "glm"
    @test dropout_fit.df[:diagnostics].Used[1] == nrow(dropout_source) - 1
end

@testset "R03 subject-within-sequence keys" begin
    source = CSV.File(joinpath(path, "csv", "rds8.csv")) |> DataFrame
    global_fit = MetidaBioeq.fda_criterion(r03_be(source), :PK)
    local_source = r03_local_ids(source)
    local_fit = MetidaBioeq.fda_criterion(r03_be(local_source), :PK)

    @test local_fit.gmr ≈ global_fit.gmr atol=1e-10
    @test local_fit.lci ≈ global_fit.lci atol=1e-10
    @test local_fit.uci ≈ global_fit.uci atol=1e-10
    @test local_fit.swr ≈ global_fit.swr atol=1e-12
    @test local_fit.critical_bound ≈ global_fit.critical_bound atol=1e-12
    @test local_fit.decision == global_fit.decision

    local_source = allowmissing(local_source, :PK)
    first_sequence = first(unique(local_source.sequence))
    other_sequence = first(filter(!=(first_sequence), unique(local_source.sequence)))
    removed = local_source.sequence .== first_sequence .&& local_source.subject .== 1
    local_source.PK[removed] .= missing
    filtered = r03_be(local_source; dropmissingsubj=true)
    keys = MetidaBioeq._subject_keys(filtered)
    @test !((first_sequence, 1) in keys)
    @test (other_sequence, 1) in keys
    @test length(unique(keys)) == length(unique(MetidaBioeq._subject_keys(r03_be(source)))) - 1
end

@testset "R03 FDA design restrictions and external controls" begin
    for (dataset, expected_sequences) in ((22, ["RTR", "TRR"]), (28, ["RRTT", "TTRR"]))
        data = CSV.File(joinpath(path, "csv", "rds$(dataset).csv")) |> DataFrame
        @test sort(unique(data.sequence)) == expected_sequences
        criterion = MetidaBioeq.fda_criterion(r03_be(data), :PK)
        @test criterion.decision == :not_evaluable
        @test occursin("Unsupported FDA replicate sequences", criterion.reason)
    end

    controls = [
        (2, 21, 102.2644, 97.2579, 107.5286, 0.113973, :pass),
        (4, 48, 137.2138, 118.6559, 158.6742, 0.569998, :fail),
        (7, 357, 89.5768, 86.4396, 92.8279, 0.332863, :pass),
        (8, 220, 81.4282, 75.5675, 87.7435, 0.686692, :pass),
        (25, 68, 87.4349, 78.2694, 97.6738, 0.722608, :pass),
    ]
    for (dataset, df, gmr, lci, uci, swr, decision) in controls
        data = CSV.File(joinpath(path, "csv", "rds$(dataset).csv")) |> DataFrame
        criterion = MetidaBioeq.fda_criterion(r03_be(data), :PK)
        @test criterion.gmr ≈ gmr atol=5e-5
        @test criterion.lci ≈ lci atol=5e-5
        @test criterion.uci ≈ uci atol=5e-5
        @test criterion.swr ≈ swr atol=5e-7
        @test criterion.decision == decision
    end

    for (dataset, bound, upper) in ((4, -0.027740, NaN), (7, -0.062847, NaN),
            (8, -0.270656, 1.012643), (25, -0.296240, 0.749059))
        data = CSV.File(joinpath(path, "csv", "rds$(dataset).csv")) |> DataFrame
        be = r03_be(data)
        criterion = MetidaBioeq.fda_criterion(be, :PK)
        @test criterion.critical_bound ≈ bound atol=5e-7
        if isfinite(upper)
            ntid = MetidaBioeq.fda_criterion(be, :PK; ntid=true)
            @test ntid.variability_upper ≈ upper atol=5e-7
            @test ntid.decision == :fail
        end
    end

    decision = estimate(r03_be(CSV.File(joinpath(path, "csv", "rds8.csv")) |> DataFrame);
        estimator="glm", method="A", rsabe=:fda).df[:decision]
    @test decision.EstimateSource[1] == "fda_subject_contrasts"
    @test decision.DFMethod[1] == "sequence_ols_residual"
end

@testset "R03 explicit reference and contrast estimability" begin
    source = CSV.File(joinpath(path, "csv", "rds4.csv")) |> DataFrame
    original = result(estimate(r03_be(source); method="A", estimator="glm"))
    renamed = copy(source)
    renamed.treatment = [value == "R" ? "Z" : "A" for value in renamed.treatment]
    renamed.sequence = [replace(value, "R" => "Z", "T" => "A") for value in renamed.sequence]
    renamed_result = result(estimate(r03_be(renamed; reference="Z"); method="A", estimator="glm"))
    @test renamed_result.PE[1] ≈ original.PE[1] atol=1e-12
    @test renamed_result.lnLCI[1] ≈ original.lnLCI[1] atol=1e-12
    @test renamed_result.lnUCI[1] ≈ original.lnUCI[1] atol=1e-12

    confounded = DataFrame(
        subject=categorical(repeat(1:4, inner=2)),
        sequence=repeat(["TR", "TR", "RT", "RT"], inner=2),
        period=repeat([1, 2], 4),
        treatment=repeat(["T", "T", "T", "T", "R", "R", "R", "R"]),
        PK=[1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7],
    )
    fitted = estimate(r03_be(confounded); method="A", estimator="glm")
    @test !fitted.df[:diagnostics].ContrastEstimable[1]
    @test fitted.df[:diagnostics].Status[1] == "not_evaluable"
    @test fitted.df[:decision].Decision[1] == :not_evaluable
    @test occursin("not estimable", fitted.df[:decision].Reason[1])
end
