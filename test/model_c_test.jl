@testset "Validation replicate (model C, registry driven)" begin
    data_path = joinpath(@__DIR__, "csv")
    references = CSV.File(joinpath(data_path, "ciref.csv")) |> DataFrame
    registry = CSV.File(joinpath(@__DIR__, "reference_status.tsv")) |> DataFrame

    for i in 1:29
        @testset "RDS $i" begin
            data = CSV.File(joinpath(data_path, "rds$i.csv")) |> DataFrame
            transform!(data, :subject => categorical, renamecols=false)
            transform!(data, :period => categorical, renamecols=false)
            be = bioequivalence(data, vars=:PK, subject=:subject, formulation=:treatment,
                period=:period, sequence=:sequence, reference="R", seqcheck=false,
                dropcheck=false, logt=false, info=false)
            beres = estimate(be, estimator="met", method="C")
            resultdf = result(beres)
            ref = references[91+i-1, :]
            status = registry[i, "status"]

            @test isfinite(resultdf.PE[1]) && isfinite(resultdf.SE[1])
            @test resultdf.GMR[1] ≈ exp(resultdf.PE[1]) * 100
            @test isapprox(beres.models[1].result.reml, ref.REMLSPSS, atol=0.01)
            if status in ("strict", "spss_warning_match")
                @test isapprox(resultdf.DF[1], ref.DFSPSS, atol=0.1)
                @test isapprox(resultdf.LCI[1], ref.LCISPSS, atol=0.01)
                @test isapprox(resultdf.UCI[1], ref.UCISPSS, atol=0.01)
            else
                @info "Reference status does not provide an unconditional CI/DF oracle" dataset=i status=status
            end
        end
    end

    @testset "RDS30 is not a positive BE reference" begin
        data = CSV.File(joinpath(data_path, "rds30.csv")) |> DataFrame
        be = bioequivalence(data, vars=:PK, subject=:subject, formulation=:treatment,
            period=:period, sequence=:sequence, reference="R", seqcheck=false,
            dropcheck=false, logt=false, info=false, warns=false)
        fitted = estimate(be, estimator="met", method="C")
        @test registry[30, "status"] == "not_estimable"
        @test fitted.df[:decision].Decision[1] != :pass
    end
end
