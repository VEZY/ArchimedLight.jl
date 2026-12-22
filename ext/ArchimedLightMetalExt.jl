module ArchimedLightMetalExt

import ArchimedLight
import Metal

ArchimedLight._auto_finite_device(::Metal.MetalBackend) = true

raster_device() = Metal.functional() ? Metal.MetalBackend() : nothing

end
