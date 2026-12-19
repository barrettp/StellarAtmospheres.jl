# A block-tridiagonal matrix, and its solution by Gaussian elimination from the surface down (SOLVE).

"""
    BlockTridiagonal(A, B, C)

A block-tridiagonal matrix of `nd` rows of blocks, each of size `n × n`: `B[:, :, d]` on the diagonal,
`A[:, :, d]` left of it and `C[:, :, d]` right of it (`A[:, :, 1]` and `C[:, :, nd]` are not used). It acts on
matrices with a column of `n` numbers for each of the `nd` block rows:
`(M * x)[:, d] = A[:, :, d] x[:, d-1] + B[:, :, d] x[:, d] + C[:, :, d] x[:, d+1]`, and `M \\ b` solves this
system. The solution scales the rows of each diagonal block to the same size before its factorization with partial
pivoting; the columns should be of comparable size.
"""
struct BlockTridiagonal{T<:Real}
    A::Array{T,3}
    B::Array{T,3}
    C::Array{T,3}
    function BlockTridiagonal(A::Array{T,3}, B::Array{T,3}, C::Array{T,3}) where {T<:Real}
        size(A) == size(B) == size(C) && size(B, 1) == size(B, 2) ||
            throw(DimensionMismatch("the three arrays of blocks must have the same size, with square blocks"))
        new{T}(A, B, C)
    end
end

# n variables at nd depths
BlockTridiagonal(n::Integer, nd::Integer) = BlockTridiagonal(zeros(n, n, nd), zeros(n, n, nd), zeros(n, n, nd))

Base.show(io::IO, M::BlockTridiagonal) =
    print(io, "BlockTridiagonal(", size(M.B, 3), " blocks of size ", size(M.B, 1), ")")

# the number of variables and of depths, checked against those of x
function verify(M::BlockTridiagonal, x::AbstractMatrix)
    n, nd = size(M.B, 1), size(M.B, 3)
    size(x) == (n, nd) || throw(DimensionMismatch("expected a $n × $nd matrix"))
    n, nd
end

function Base.:*(M::BlockTridiagonal, x::AbstractMatrix)
    n, nd = verify(M, x)
    y = zeros(promote_type(eltype(M.B), eltype(x)), n, nd)
    for d in 1:nd
        mul!(view(y, :, d), view(M.B, :, :, d), view(x, :, d))
        d > 1 && mul!(view(y, :, d), view(M.A, :, :, d), view(x, :, d - 1), true, true)
        d < nd && mul!(view(y, :, d), view(M.C, :, :, d), view(x, :, d + 1), true, true)
    end
    y
end

function Base.:\(M::BlockTridiagonal, b::AbstractMatrix)
    n, nd = verify(M, b)
    R = float(promote_type(eltype(M.B), eltype(b)))
    α = zeros(R, n, n, nd - 1)                  # x[:, d] = x̂[:, d] - α[:, :, d] x[:, d+1]
    x = R.(b)
    for d in 1:nd
        B = R.(view(M.B, :, :, d))
        if d > 1
            A = view(M.A, :, :, d)
            mul!(view(x, :, d), A, view(x, :, d - 1), -1, 1)
            mul!(B, A, view(α, :, :, d - 1), -1, 1)
        end
        d < nd && (α[:, :, d] .= view(M.C, :, :, d))
        for i in 1:n
            largest = maximum(abs, view(B, i, :))
            largest > 0 || continue
            B[i, :] ./= largest
            x[i, d] /= largest
            d < nd && (α[i, :, d] ./= largest)
        end
        F = lu!(B)
        ldiv!(F, view(x, :, d))
        d < nd && ldiv!(F, view(α, :, :, d))
    end
    for d in nd-1:-1:1
        mul!(view(x, :, d), view(α, :, :, d), view(x, :, d + 1), -1, 1)
    end
    x
end
