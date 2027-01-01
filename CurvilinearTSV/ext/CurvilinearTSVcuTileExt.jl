module CurvilinearTSVcuTileExt

using CurvilinearTSV
using CUDA
using cuTile

include("CUDAHelpers.jl")

function __init__()
    CurvilinearTSV.Backends._CUTILE_AVAILABLE_HOOK[] = () -> CUDA.functional()
end

export CurvilinearTSVcuTileExt

end
