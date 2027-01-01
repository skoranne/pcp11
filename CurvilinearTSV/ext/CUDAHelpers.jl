module CUDAHelpers

using LinearAlgebra
using CUDA
using CurvilinearTSV

export CUDAHelpers

@inline function _wrap_op(trans::Char, A)
    (trans == 'N' || trans == 'n') && return A
    (trans == 'T' || trans == 't') && return transpose(A)
    (trans == 'C' || trans == 'c') && return adjoint(A)
    throw(ArgumentError("invalid transpose flag '$trans' (expected 'N', 'T', or 'C')"))
end

gpu_allocate!(arr::CuArray, val::Number) = (arr .= val; arr)
gpu_fill!(arr::CuArray, val::Number) = (arr .= val; arr)
gpu_mul!(dest::CuArray, src::CuArray) = (copyto!(dest, src); dest)
gpu_axpy!(a::Number, x::CuArray, y::CuArray) = (y .+= a .* x; y)
gpu_dot(x::CuArray, y::CuArray) = dot(x, y)
gpu_norm(x::CuArray) = norm(x)

function gpu_gemv!(trans::Char, alpha::Number, A::CuMatrix, x::CuVector, beta::Number, y::CuVector)
    mul!(y, _wrap_op(trans, A), x, alpha, beta)
    return y
end

function gpu_gemm!(transA::Char, transB::Char, alpha::Number, A::CuMatrix, B::CuMatrix, beta::Number, C::CuMatrix)
    mul!(C, _wrap_op(transA, A), _wrap_op(transB, B), alpha, beta)
    return C
end

gpu_lufact!(A::CuMatrix) = lu!(A)
gpu_linsolve!(A::CuMatrix, b::CuVecOrMat) = A \ b

gpu_cublas_gemm!(transA::Char, transB::Char, alpha::Number, A::CuMatrix, B::CuMatrix, beta::Number, C::CuMatrix) =
    gpu_gemm!(transA, transB, alpha, A, B, beta, C)

gpu_cublas_gemv!(trans::Char, alpha::Number, A::CuMatrix, x::CuVector, beta::Number, y::CuVector) =
    gpu_gemv!(trans, alpha, A, x, beta, y)

gpu_cublas_dot(x::CuVector, y::CuVector) = dot(x, y)
gpu_cublas_axpy!(alpha::Number, x::CuVector, y::CuVector) = gpu_axpy!(alpha, x, y)
gpu_cublas_nrm2(x::CuVector) = norm(x)
gpu_cublas_copy!(x::CuVector, y::CuVector) = (copyto!(y, x); y)
gpu_cublas_scal!(alpha::Number, x::CuVector) = (x .*= alpha; x)
gpu_cublas_set_matrix!(A::CuMatrix, B) = (copyto!(A, B); A)
gpu_cublas_get_matrix!(A::CuMatrix, B) = (copyto!(B, A); B)
gpu_cublas_set_vector!(x::CuVector, v) = (copyto!(x, v); x)
gpu_cublas_get_vector!(x::CuVector, v) = (copyto!(v, x); v)

function gpu_cublas_sgemm!(transA::Char, transB::Char, m::Int, n::Int, k::Int,
                           alpha::Number, A::CuMatrix, lda::Int, B::CuMatrix, ldb::Int,
                           beta::Number, C::CuMatrix, ldc::Int)
    return gpu_gemm!(transA, transB, alpha, A, B, beta, C)
end

function gpu_cublas_sgemv!(trans::Char, m::Int, n::Int, alpha::Number, A::CuMatrix, lda::Int,
                           x::CuVector, incx::Int, beta::Number, y::CuVector, incy::Int)
    return gpu_gemv!(trans, alpha, A, x, beta, y)
end

end
