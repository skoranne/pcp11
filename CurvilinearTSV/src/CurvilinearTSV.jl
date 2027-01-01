module CurvilinearTSV

using StaticArrays
using SpecialFunctions
using Krylov
using ArnoldiMethod
using FastGaussQuadrature
using JSON3

import LinearAlgebra: mul!, ldiv!
import SparseArrays: spzeros

include("Backends.jl")
include("Geometry/Curves2D.jl")

# Boundary integral solver: contour/surface discretization, quadrature, kernels, assembly,
# electrostatics, inductance, and finite-conductivity skin-effect eddy-current BIE.
module BIE
using LinearAlgebra
using StaticArrays
using SpecialFunctions
using Krylov
using FastGaussQuadrature
using ..Backends
import ..Geometry: AbstractCurve2D, Circle2D, Ellipse2D, Teardrop2D, FourierStar2D, OffsetCurve2D,
                   curve_derivatives, curve_jet3, eval_jet, verify_offset_regularity,
                   AbstractSurface3D, Sphere3D, sample_sphere_3d,
                   TSVMaterialStack, eps_ox, eps_si, eps_ild, complex_eps_si,
                   CladdedTSV2D, HBMTSVArray2D,
                   build_hbm_gsg_array, build_hbm_differential_array, build_hbm_4x4_staggered_array

include("Geometry/Discretize2D.jl")
include("Geometry/Surfaces3D.jl")
include("Quadrature/Quadrature2D.jl")
include("Quadrature/Quadrature3D.jl")
include("Kernels/GreensFunctions.jl")
include("Kernels/LinearSolvers.jl")
include("Kernels/AssembleCPU.jl")
include("Physics/Electrostatics.jl")
include("Physics/Inductance.jl")

export DiscretizedCurve2D, discretize, kress_log_weights, fourier_upsample_matrix, close_eval_upsample_factor
export ProlateSpheroid3D, CurvilinearTSV3D, CurvedPatch3D, SurfaceMesh3D,
       discretize_surface, surface_area, surface_volume, load_gmsh_msh
export assemble_slp_2d, assemble_dlp_2d, assemble_adlp_2d, tiled_slp_matvec_2d,
       assemble_modified_helmholtz_2d, assemble_bie_3d
export solve_capacitance_2d_exterior, solve_capacitance_2d_coaxial,
       solve_multidielectric_2d, solve_poisson_2d_annular,
       solve_capacitance_3d_isolated, solve_capacitance_3d_coaxial,
       solve_capacitance_3d_multi, solve_poisson_3d_shell
export logarithmic_capacity, hf_inductance_2d, partial_mutual_inductance, partial_self_inductance,
       partial_inductance_matrix, loop_inductance,
       solve_internal_impedance_2d, solve_skin_rl_2d, MU0, EPS0
end # module BIE

const Quadrature = BIE
const Kernels = BIE
const Physics = BIE

export Backends, Geometry, BIE, Quadrature, Kernels, Physics

end
