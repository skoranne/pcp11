# Linear solvers (direct LU & checked Krylov GMRES) dispatched across CPU/CUDA/cuTile backends.
# Never returns an unconverged Krylov iterate silently.

function solve_linear_system(A::AbstractMatrix{T}, b::AbstractVector{T},
                             ::CPUBackend=CPUBackend();
                             method::Symbol=:auto, rtol::Float64=1e-12) where {T<:Number}
    n = size(A, 1)
    if method === :direct || (method === :auto && n <= 1500)
        return lu(A) \ b
    else
        x, stats = Krylov.gmres(A, b; rtol=rtol, atol=1e-14, itmax=min(max(n, 500), 1500))
        if stats.solved
            return x
        elseif method === :auto
            return lu(A) \ b
        else
            throw(ErrorException("Krylov.gmres failed to converge in $(stats.niter) iterations"))
        end
    end
end

function solve_linear_system(A::AbstractMatrix{T}, B::AbstractMatrix{T},
                             ::CPUBackend=CPUBackend()) where {T<:Number}
    return lu(A) \ B
end
