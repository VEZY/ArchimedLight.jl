module AnalyticChecks

import ArchimedLight, Dates, GeometryBasics, MultiScaleTreeGraph, PlantGeom
using LinearAlgebra: norm, cross
using StaticArrays: SVector
using Test
const AL = ArchimedLight
include(joinpath(@__DIR__, "..", "..", "test", "synthetic_scene_support.jl"))

function check_band(budget, band, input, leaf, soil, opaque, cover, strip)
    # Every downward leaf ray hits the ground. Uniform emission by the ground
    # sends the covered fraction of its upward rays to the leaf at any angle.
    down = leaf / 2
    up = opaque ? soil : soil / 2
    back = cover * up
    L0, G0 = input * cover, input * (1 - cover)
    L = (L0 + back * G0) / (1 - back * down)
    G = G0 + down * L
    initial = getproperty(budget.incident_energy.initial, band)
    total = getproperty(budget.incident_energy.total, band)
    absorbed = getproperty(budget.absorbed_energy.total, band)
    tol = 1e-10 * input # solver threshold 1e-12, maximum round-trip gain 0.27
    @test abs(sum(values(initial)) - input) <= tol
    @test abs(initial[1] - L0) <= strip * input + tol
    @test abs(total[2] - initial[2] - down * total[1]) <= tol
    @test abs(total[1] - initial[1] - back * total[2]) <= strip * up * total[2] + tol
    @test abs(absorbed[1] - (1 - leaf) * total[1]) <= tol
    @test abs(absorbed[2] - (1 - soil) * total[2]) <= tol
    @test 0 <= sum(values(absorbed)) <= input
    # Escape estimated using continuous coverage, independently of pixel hits.
    # This residual measures a view-factor error, not a loss of primary energy.
    escaped = down * total[1] + (soil - back) * total[2]
    balance = sum(values(absorbed)) + escaped - input
    @test abs(balance) <= strip * up * total[2] + tol
    return (; band, max_error_J=max(abs(total[1] - L), abs(total[2] - G)), balance_J=balance,
        primary_cover_error=initial[1] / input - cover,
        return_cover_error=(total[1] - initial[1]) / (up * total[2]) - cover)
end

"""
    AnalyticChecks.run()

Check first contact, repeated exchanges, absorption and escape on a periodic
1 m² tile with one leaf covering 3/4 of a continuous ground component.
Check an aligned vertical beam and spatial convergence under an oblique sky.
"""
function run()
    cover = 0.75
    scene = _synthetic_horizontal_scene([
        (x0=0., x1=cover, y0=0., y1=1., z=0.25, group="plant", object_id=1),
        (x0=0., x1=1., y0=0., y1=1., z=0., group="soil", object_id=2),
    ])
    zenith = AL.SkyState(180., 90., 100., 150., 1., 0.)
    oblique = AL.SkyState(135., 35., 100., 150., 0.6, 0.4)
    rows = NamedTuple[]
    @testset "Periodic leaf and ground, closed-form energy budget" begin
        for opaque in (true, false)
            ground = opaque ? AL.opaque(par=0.2, nir=0.8) : AL.translucent(par=0.2, nir=0.8)
            models = AL.models_for(
                "plant" => ("plate" => AL.translucent(par=0.15, nir=0.9),),
                "soil" => ("plate" => ground,),
            )
            coarse = Dict{Symbol,Float64}()
            for (sky, sectors, n) in ((zenith, 1, 32), (oblique, 16, 32), (oblique, 16, 128))
                options = AL.LightOptions(; toricity=true, pixel_size=1/n, area_ratio=false,
                    turtle_sectors=sectors, all_in_turtle=true, scattering=true,
                    scattering_max_iter=100, scattering_stop_ratio=1e-12)
                sim = AL.LightSimulation(scene, models; options, interception_backend=:raster_cpu)
                step = AL.run_light(sim, sky; step_duration_seconds=1.0)
                @test step.scattering.converged
                # A translated strip spans an integer number of columns. When
                # it crosses y=0, signed scanline rounding can lose one row
                # before periodic wrapping. At zenith all edges are aligned.
                strip = sectors == 1 ? 0.0 : cover / n
                for args in ((:par, 100., 0.15, 0.2), (:nir, 150., 0.9, 0.8))
                    row = check_band(step.budget, args..., opaque, cover, strip)
                    push!(rows, (; opaque, sectors, pixels_per_m=n, row...))
                    if sectors == 1
                        @test row.max_error_J <= 1e-10 * args[2]
                    elseif n == 32
                        coarse[row.band] = row.max_error_J
                    else
                        # Require at least a factor two improvement for 4× finer pixels.
                        @test row.max_error_J <= coarse[row.band] / 2 + 1e-10 * args[2]
                    end
                end
            end
        end
    end
    return rows
end

end
