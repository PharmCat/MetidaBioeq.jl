# MetidaBioeq
# Copyright © 2022-2025 Vladimir Arnautov aka PharmCat <mail@pharmcat.net>
# SPDX-License-Identifier: MIT
module MetidaBioeq

    using Metida, GLM, MixedModels, DataFrames, CategoricalArrays, Distributions, StatsBase
    using StatsModels, Tables, LinearAlgebra

    import Base: show

    import MetidaBase: cvfromsd, cvfromvar, sdfromcv

    export result, bioequivalence, estimate, makeseq, variance, cvfromsd, sdfromcv

    include("types.jl")
    include("prepare.jl")
    include("decision.jl")
    include("abel.jl")
    include("fda.jl")
    include("bioequivalence.jl")

end 
