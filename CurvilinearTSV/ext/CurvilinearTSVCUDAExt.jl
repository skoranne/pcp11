module CurvilinearTSVCUDAExt

using CurvilinearTSV
using CUDA

include("CUDAHelpers.jl")

function __init__()
    CurvilinearTSV.Backends._CUDA_AVAILABLE_HOOK[] = () -> CUDA.functional()
end

export CurvilinearTSVCUDAExt

end
