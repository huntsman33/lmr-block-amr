-- job.lua: Mach 3 flow over a 15-degree wedge, steady Newton-Krylov, with block AMR settings.
--
-- Flow and solver settings follow examples/lmr/2D/wedge (Ghia et al. 2010),
-- except that the steady solve stops at a relative residual of 1e-10 and the
-- van Albada limiter is smoothed (epsilon_van_albada, below).
-- Oblique-shock theory: beta = 32.240 deg, p2/p1 = 2.8216, rho2/rho1 = 2.0324,
-- T2/T1 = 1.3883, M2 = 2.2549.

require 'amr'

fileFmt = os.getenv("LMR_FILE_FORMAT") or "rawbinary"

config.solver_mode = 'steady'
config.dimensions = 2
config.axisymmetric = false
config.print_count = 1
config.field_format = fileFmt
config.grid_format = fileFmt

nsp, nmodes, gm = setGasModel('ideal-air.gas')
gs = GasState:new{gm}
M_inf = 3.0
gs.p = 100.0e3 -- Pa
gs.T = 300.0 -- K
gm:updateThermoFromPT(gs)
gm:updateSoundSpeed(gs)
V_inf = M_inf * gs.a
inflow = FlowState:new{p=gs.p, T=gs.T, velx=V_inf}

flowDict = {initial=inflow}
bcDict = {
   inflow = InFlowBC_Supersonic:new{flowState=inflow},
   outflow = OutFlowBC_SimpleExtrapolate:new{},
   wall = WallBC_WithSlip:new{}
}
makeFluidBlocks(bcDict, flowDict)

-- Block AMR (read by lmr-amr adapt). Base 32 cells per unit length, two levels: finest 128.
-- WEDGE_BS sets the cells per leaf block in each direction (default 8).
local bs = tonumber(os.getenv("WEDGE_BS") or "8")
config.amr = {
   enabled = true,
   mode = "block",
   max_level = 2,
   block_size = {bs, bs},
   sensor = "pressure_jump",
   f_refine = 0.1,
   f_coarsen = 0.05,
   buffer_blocks = 1,
   -- WEDGE_CYCLES=n adapts in the loop (n cycles in one lmr run) instead of offline with lmr-amr.
   steady_cycles = tonumber(os.getenv("WEDGE_CYCLES") or "0"),
}

config.flux_calculator = "ausmdv"
config.apply_entropy_fix = false
config.interpolation_order = 2
config.extrema_clipping = false
-- The default (1e-12) makes the structured van Albada limiter a hard switch in
-- flat regions: Newton then freezes in a two-step cycle in the post-shock
-- plateau on fine, many-block meshes (N=128 in 128 blocks stalled at 4.6e-6;
-- with 1e-6 the same state converged in 5 steps). Shock limiting is unaffected,
-- because the squared jumps there are many orders larger than epsilon.
config.epsilon_van_albada = 1.0e-6
config.thermo_interpolator = "rhop"
config.viscous = false
config.residual_smoothing = false

NewtonKrylovGlobalConfig{
   number_of_steps_for_setting_reference_residuals = 0,
   max_newton_steps = 1500,
   stop_on_relative_residual = 1.0e-10,
   number_of_phases = 1,
   inviscid_cfl_only = true,
   use_line_search = false,
   use_physicality_check = false,
   use_scaling = true,
   max_linear_solver_iterations = 50,
   max_linear_solver_restarts = 0,
   frechet_derivative_perturbation = 1.0e-50,
   use_preconditioner = true,
   preconditioner = "ilu",
   ilu_fill = 0,
   total_snapshots = 3,
   steps_between_snapshots = 5,
   steps_between_diagnostics = 1
}

NewtonKrylovPhase:new{
   residual_interpolation_order = 2,
   jacobian_interpolation_order = 2,
   frozen_preconditioner = true,
   steps_between_preconditioner_update = 5,
   use_adaptive_preconditioner = false,
   frozen_limiter_for_jacobian = false,
   linear_solve_tolerance = 0.01,
   use_auto_cfl = true,
   threshold_relative_residual_for_cfl_growth = 1.0,
   start_cfl = 1.0,
   max_cfl = 1.0e6,
   auto_cfl_exponent = 1.0
}
