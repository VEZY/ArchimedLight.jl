@testitem "Analytic periodic absorption and escape" tags = [:synthetic, :fast, :scattering_reference] begin
    include(joinpath(@__DIR__, "..", "validation", "monte_carlo", "analytic.jl"))
    AnalyticChecks.run()
end

@testitem "Independent Julia tracer on periodic planes" tags = [:synthetic, :fast, :scattering_reference] begin
    using Statistics: mean
    using LinearAlgebra: normalize
    include(joinpath(@__DIR__, "..", "validation", "monte_carlo", "trace.jl"))
    T = PeriodicTracer
    function planes(leaves=(); opaque=false, reverse=false, width=2.0)
        vertices = T.Vec[]
        faces = NTuple{3,Int}[]
        ids, areas = Int[], Float64[]
        for (id, (x, w, z)) in enumerate(((0.,2.,0.), leaves...))
            i = length(vertices)
            append!(vertices, [T.Vec(x,0,z), T.Vec(x+w,0,z), T.Vec(x+w,3,z), T.Vec(x,3,z)])
            for f in ((i+1,i+2,i+3), (i+1,i+3,i+4))
                push!(faces, reverse && id == 1 ? (f[1],f[3],f[2]) : f)
                push!(ids, id)
            end
            push!(areas, 3w)
        end
        soil = [i == 1 for i in eachindex(areas)]
        return T.Geometry(vertices, faces, ids, width, 3., areas, soil; opaque)
    end
    sample(s; n=2000, threaded=true) = T.trace(s; seed=123, batches=5, paths=n, threaded)
    sky(g, q) = T.scene(g, q, [T.UP], [1.])
    ground = planes()
    isolated = sky(ground, [1.])
    for (i,r) in enumerate(sample(isolated))
        @test r.batch == i - 1 && r.n == 2000
        @test r.nir_total == r.nir_soil == r.par_total == r.par_soil == r.escape_uniform == 1
        @test r.sky_nir_total == r.sky_nir_soil == r.sky_par_total == r.sky_par_soil == 1
        @test r.first_veg == r.nir_first_bounce == 0
    end
    @test T.ray(ground, T.Vec(1,1.5,2), normalize(T.Vec(2,3,-1))) == 1
    @test T.ray(ground, T.Vec(1,1.5,0), T.UP) == 0

    # A full-width upper plane straddles the seam. In each band d is the
    # downward fraction at the leaf and u the upward fraction at the soil.
    leaf = ((1.25,2.,1.),)
    for opaque in (true,false)
        g = planes(leaf; opaque)
        s = sky(g, [0.,1.])
        @test sample(s) == sample(s; threaded=false)
        # A change in winding swaps the two equally likely lobes for a
        # translucent surface. Only the opaque soil has a fixed upward lobe.
        flipped = sky(planes(leaf; opaque, reverse=true), [0.,1.])
        if opaque
            @test sample(s) == sample(flipped)
        else
            @test mean(r.nir_total for r in sample(flipped; n=40_000)) ≈ 1/(1-0.45) atol=0.02
        end
        @test T.ray(g, T.Vec(0.1,1,2), -T.UP) == T.ray(g, T.Vec(1.9,1,2), -T.UP) == 2
        rows = sample(s; n=40_000)
        average(field) = mean(getproperty(r, field) for r in rows)
        @test average(:first_veg) == 1
        @test average(:escape_uniform) ≈ (opaque ? 1/3 : 1/2) atol=0.007
        @test average(:nir_first_bounce) ≈ 0.45 atol=0.007
        @test average(:square_W) ≈ 5.99474687095 atol=0.22
        for (band, d, u) in ((:nir,0.45,opaque ? 0.30 : 0.45), (:par,0.075,opaque ? 0.10 : 0.075))
            for prefix in ("", "sky_")
                @test average(Symbol(prefix, band, "_total")) ≈ (1+d)/(1-d*u) atol=0.02
                @test average(Symbol(prefix, band, "_soil")) ≈ d/(1-d*u) atol=0.01
            end
        end
        alternate = sample(sky(g, [1.,0.]); n=40_000)
        @test getproperty.(rows, :sky_nir_total) == getproperty.(alternate, :sky_nir_total)
        @test mean(r.nir_soil for r in alternate) ≈ 1/(1-0.45*(opaque ? 0.30 : 0.45)) atol=0.01
    end

    # Two aligned half-width leaves cover the entire plot at 45 degrees.
    stack = planes(((0.,1.,1.), (0.,1.,2.)))
    d = normalize(T.Vec(1,0,1))
    for (directions, weights, exact) in (([T.UP],[1.],0.5), ([d],[1.],1.),
            ([T.Vec(1e-17,0,1), T.Vec(-d[1],0,d[3])],[1.,3.],0.875))
        s = T.scene(stack, [0.,0.,1.], directions, weights)
        @test mean(r.first_veg for r in sample(s; n=5000)) ≈ exact atol=0.02
    end
    # Invalid geometry must fail before tracing or weighting a zero-area face.
    v = [T.Vec(0,0,0), T.Vec(2,0,0), T.Vec(0,3,0), T.Vec(2,3,0)]
    faces = [(1,2,3), (2,4,3)]
    tile(vertices=v; ids=[1,1], areas=[6.], flags=[true]) =
        T.Geometry(vertices, faces, ids, 2., 3., areas, flags)
    @test_throws ArgumentError tile(v[1:3])
    @test_throws ArgumentError tile([v[1:3]; [T.Vec(2,3,0.2)]])
    @test_throws ArgumentError tile([v[1:3]; [T.Vec(2,NaN,0)]])
    @test_throws ArgumentError tile(; ids=[1,2])
    @test_throws ArgumentError tile(; areas=[5.])
    @test_throws ArgumentError tile(; flags=[false])
    @test_throws ArgumentError sky(tile(; areas=[6.,0.], flags=[true,false]), [0.,1.])

    # The tree and a direct scan must find the same organ for oblique rays.
    # A larger shuffled mesh exercises internal nodes at several depths.
    n = 173
    bands = [(2 * mod(51i,n)/n, 2/n, 1.) for i in 1:n]
    mesh = planes(bands)
    root = first(mesh.tree)
    leafnode = T.BVHNode(root.lo, root.hi, 0, 0, root.faces)
    scan = T.Geometry(mesh.width, mesh.depth, mesh.opaque, mesh.organs,
        mesh.area_cdf, mesh.tile, [leafnode])
    for i in 1:n
        origin = T.Vec((i-0.5)*2/n,0.3,2.)
        @test T.ray(mesh, origin, -T.UP) == 1 + findfirst(b -> b[1] < origin[1] < b[1]+b[2], bands)
        @test T.ray(mesh, origin, -d) == T.ray(scan, origin, -d)
    end
    for z in (-0.25, 0.)
        @test_throws ArgumentError planes(((0.,2.,z),); opaque=true)
    end
    for w in (0., 1., Inf)
        @test_throws ArgumentError planes(; width=w)
    end
    for weights in ([NaN], [0.], [-1.], [1.,1.])
        @test_throws ArgumentError T.scene(ground, [1.], [T.UP], weights)
        @test_throws ArgumentError sky(ground, weights)
    end
    @test_throws ArgumentError T.scene(ground, [1.], [-T.UP], [1.])
    @test_throws ArgumentError T.trace(isolated; paths=0)
    @test_throws ArgumentError T.trace(isolated; batches=0)
end
