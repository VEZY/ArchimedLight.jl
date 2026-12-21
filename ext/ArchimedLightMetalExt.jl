module ArchimedLightMetalExt

import ArchimedLight
import Metal

raster_device() = Metal.functional() ? Metal.MetalBackend() : nothing

end
