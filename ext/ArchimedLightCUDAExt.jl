module ArchimedLightCUDAExt

import ArchimedLight
import CUDA

raster_device() = CUDA.functional() ? ArchimedLight.KernelAbstractions.get_backend(CUDA.zeros(Float32, 0)) : nothing

end
