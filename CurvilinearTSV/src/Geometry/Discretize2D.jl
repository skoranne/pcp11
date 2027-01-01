# Periodic trapezoidal discretization of smooth closed 2D contours.

struct DiscretizedCurve2D{C<:AbstractCurve2D}
    curve::C
    N::Int
    t::Vector{Float64}
    pts::Vector{SVector{2,Float64}}
    normals::Vector{SVector{2,Float64}}
    speeds::Vector{Float64}
    weights::Vector{Float64}
    curvatures::Vector{Float64}
    bbox_min::SVector{2,Float64}
    bbox_max::SVector{2,Float64}
end

"""
    discretize(curve, N) -> DiscretizedCurve2D

Sample a smooth closed contour at `N` equispaced parameter values (`N` even for Kress quadrature).
"""
function discretize(curve::AbstractCurve2D, N::Int)
    t = [2pi * j / N for j in 0:N-1]
    pts = Vector{SVector{2,Float64}}(undef, N)
    normals = similar(pts)
    speeds = Vector{Float64}(undef, N)
    curvatures = Vector{Float64}(undef, N)
    xmin = Inf; ymin = Inf; xmax = -Inf; ymax = -Inf
    @inbounds for j in 1:N
        x, dx, ddx = curve_derivatives(curve, t[j])
        s = hypot(dx[1], dx[2])
        pts[j] = x
        speeds[j] = s
        normals[j] = SVector(dx[2], -dx[1]) / s
        curvatures[j] = (dx[1] * ddx[2] - dx[2] * ddx[1]) / (s * s * s)
        x[1] < xmin && (xmin = x[1]); x[1] > xmax && (xmax = x[1])
        x[2] < ymin && (ymin = x[2]); x[2] > ymax && (ymax = x[2])
    end
    return DiscretizedCurve2D(curve, N, t, pts, normals, speeds, speeds .* (2pi / N), curvatures,
                              SVector(xmin, ymin), SVector(xmax, ymax))
end
