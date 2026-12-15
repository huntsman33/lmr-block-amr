-- job.lua: Mach 6 argon over a sphere, steady Newton-Krylov, with block AMR settings.
--
-- Flow of a CFD course tutorial (p = 10 kPa, T = 300 K, M = 6, ideal
-- argon), solved steady with the verification-grade NK settings and smoothed
-- limiter of ../wedge. Exact check: stagnation pressure = Rayleigh pitot pressure.

require 'amr'

fileFmt = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.solver_mode = "steady"
config.axisymmetric = true
config.dimensions = 2
config.field_format = fileFmt
config.grid_format = fileFmt
setGasModel('ideal-argon.gas')

p_inf = 10.0e3 -- Pa
T_inf = 300.0  -- K
M_inf = 6.0
tmp = FlowState:new{p=p_inf, T=T_inf}
u_inf = M_inf * tmp.a
inflow = FlowState:new{p=p_inf, T=T_inf, velx=u_inf}
-- Initial state, from SPHERE_INIT:
--   a number f in (0, 1): free-stream p and T, moving at f times the free-stream speed
--   (default 0.2); "freestream": the inflow state everywhere; "rest": the
--   tutorial's still gas, p = 2 kPa.
-- A partial fill is needed for the steady solver. On the N = 8 mesh, f = 0.5
-- and 0.2 converge (about 105 steps), while "freestream", f = 0.1 and "rest"
-- all fail the thermodynamic update in a nose cell on the first Newton step.
-- On the N = 16 and 32 meshes f = 0.5 fails the same way; f = 0.2 starts.
local init = os.getenv("SPHERE_INIT") or "0.2"
if init == "freestream" then
   initial = inflow
elseif init == "rest" then
   initial = FlowState:new{p=2.0e3, T=T_inf}
else
   initial = FlowState:new{p=p_inf, T=T_inf, velx=tonumber(init) * u_inf}
end
print("Sphere initial state: " .. init)

flowDict = {initial=initial, inflow=inflow}
-- The axis (south) and the sphere (east) default to slip walls.
bcDict = {
   inflow = InFlowBC_Supersonic:new{flowState=inflow},
   outflow = OutFlowBC_Simple:new{}
}
makeFluidBlocks(bcDict, flowDict)

-- Block AMR (read by lmr-amr adapt). Base N = 8, two levels: finest equals N = 32.
local bs = tonumber(os.getenv("SPHERE_BS") or "8")
config.amr = {
   enabled = true,
   mode = "block",
   max_level = 2,
   block_size = {bs, bs},
   sensor = "pressure_jump",
   f_refine = 0.1,
   f_coarsen = 0.05,
   buffer_blocks = 1,
   -- SPHERE_CYCLES=n adapts in the loop (n cycles in one lmr run) instead of offline with lmr-amr.
   steady_cycles = tonumber(os.getenv("SPHERE_CYCLES") or "0"),
}

config.flux_calculator = "ausmdv"
config.interpolation_order = 2
config.extrema_clipping = false
config.epsilon_van_albada = 1.0e-6

NewtonKrylovGlobalConfig{
   number_of_steps_for_setting_reference_residuals = 0,
   max_newton_steps = 1500,
   stop_on_relative_residual = 1.0e-10,
   number_of_phases = 1,
   inviscid_cfl_only = true,
   -- A cold start on the fine (N = 32) mesh fails a cell update ahead of the
   -- nose after ~290 steps at CFL ~2 without these; with them it converges.
   -- They change the path to the steady state, not the converged solution.
   use_line_search = true,
   use_physicality_check = true,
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
