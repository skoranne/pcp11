# Periodic trapezoidal discretization of smooth closed 2D contours.
# Provides `DiscretizedCurve2D` and `discretize`, which the assembly routines in
# Kernels/AssembleCPU.jl and the solvers in Physics/Electrostatics.jl require.
#
# Nodes are t_j = 2π j / N, j = 0..N-1, on a counter-clockwise parametrisation x(t).
#   speeds[j]     = |x'(t_j)|
#   weights[j]    = |x'(t_j)| 2π/N                      (arc-length quadrature weight)
#   normals[j]    = (x'_2, -x'_1)/|x'|                  (outward for a CCW contour)
#   curvatures[j] = (x'_1 x''_2 - x'_2 x''_1)/|x'|^3    (positive on convex CCW arcs)

struct DiscretizedCurve2D{C<:AbstractCurve2D}
    curve::C
    N::Int
    t::Vector{Float64}
    pts::Vector{SVector{2,Float64}}
    normals::Vector{SVector{2,Float64}}
    speeds::Vector{Float64}
    weights::Vector{Float64}
    curvatures::Vector{Float64}
end

# Polar contours x(θ) = c + r(θ)(cos θ, sin θ): return (r, r', r'')
_radial(c::Circle2D, θ) = (c.R, 0.0, 0.0)
_radial(c::Teardrop2D, θ) = (c.R + 0.5 * c.h * (1 - cos(θ)), 0.5 * c.h * sin(θ), 0.5 * c.h * cos(θ))
function _radial(c::FourierStar2D, θ)
    r, dr, ddr = c.R, 0.0, 0.0
    for (k, ck) in enumerate(c.coefficients)
        r += ck * cos(k * θ)
        dr -= k * ck * sin(k * θ)
        ddr -= k * k * ck * cos(k * θ)
    end
    return (r, dr, ddr)
end

# (x, x', x'') at parameter θ
function curve_derivatives(c::Union{Circle2D,Teardrop2D,FourierStar2D}, θ::Float64)
    r, dr, ddr = _radial(c, θ)
    er = SVector(cos(θ), sin(θ))
    eθ = SVector(-sin(θ), cos(θ))
    return (c.center + r * er, dr * er + r * eθ, (ddr - r) * er + 2 * dr * eθ)
end

function curve_derivatives(c::Ellipse2D, θ::Float64)
    c0, s0 = cos(c.theta0), sin(c.theta0)
    rot(u, v) = SVector(c0 * u - s0 * v, s0 * u + c0 * v)
    return (c.center + rot(c.a * cos(θ), c.b * sin(θ)),
            rot(-c.a * sin(θ), c.b * cos(θ)),
            rot(-c.a * cos(θ), -c.b * sin(θ)))
end

"""
    discretize(curve, N) -> DiscretizedCurve2D

Sample a smooth closed contour at `N` equispaced parameter values (N even for Kress quadrature).
"""
function discretize(curve::AbstractCurve2D, N::Int)
    t = [2pi * j / N for j in 0:N-1]
    pts = Vector{SVector{2,Float64}}(undef, N)
    normals = similar(pts)
    speeds = Vector{Float64}(undef, N)
    curvatures = Vector{Float64}(undef, N)
    for j in 1:N
        x, dx, ddx = curve_derivatives(curve, t[j])
        s = sqrt(dx[1]^2 + dx[2]^2)
        pts[j] = x
        speeds[j] = s
        normals[j] = SVector(dx[2], -dx[1]) / s
        curvatures[j] = (dx[1] * ddx[2] - dx[2] * ddx[1]) / s^3
    end
    return DiscretizedCurve2D(curve, N, t, pts, normals, speeds, speeds .* (2pi / N), curvatures)
end
