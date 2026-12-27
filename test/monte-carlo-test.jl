@testitem "Analytic periodic absorption and escape" tags = [:synthetic, :fast, :scattering_reference] begin
    include(joinpath(@__DIR__, "..", "validation", "monte_carlo", "analytic.jl"))
    AnalyticChecks.run()
end
