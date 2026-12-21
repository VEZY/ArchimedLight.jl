module SelectedOutputBench

import ArchimedLight as AL
import PlantSimEngine as PSE
using Dates: Minute
include("../light_vector.jl")

function setup(directional)
    sim, _ = LightVectorBench.fixture(true)
    row = (duration=Minute(10), sun_azimuth_deg=185., sun_elevation_deg=65.,
           Ri_PAR_f=230., Ri_NIR_f=160., direct_fraction=0.8)
    bud_vars = directional ? (:Ri_PAR_0_f, :light_vector) : (:Ri_PAR_0_f,)
    model = AL.ArchimedLightModel(sim; output_schema=(:aPPFD, bud_vars...))
    writer = PSE.ModelSpec(model; name=:light, on=PSE.One(scale=:Scene),
        outputs_to=(
            PSE.OutputTo(PSE.Many(scale=:Leaf, within=PSE.SceneScope()); vars=(:aPPFD,)),
            PSE.OutputTo(PSE.Many(scale=:Bud, within=PSE.SceneScope()); vars=bud_vars),
        ))
    runtime = PSE.CompositeModel(sim.scene.mtg; applications=(writer,), environment=row)
    return PSE.run!(runtime; outputs=:none)
end

function run_cases(; samples=31)
    scalar = setup(false)
    vector = setup(true)
    LightVectorBench.measure((
        scalar=() -> PSE.continue!(scalar; steps=1),
        vector=() -> PSE.continue!(vector; steps=1),
    ), samples, 20)
end

end
