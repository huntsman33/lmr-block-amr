-- job.lua: Mach 1.5 flow over a 20-degree cone, steady Newton-Krylov, with block AMR settings.
--
-- Flow of examples/lmr/2D/sharp-cone-20-degrees/sg-minimal (steady.lua). Its NK
-- settings are demonstration-grade and do not converge on refined meshes, so
-- this case uses the verification-grade settings of the wedge example, and the
-- smoothed van Albada limiter (see ../wedge/README.md).
-- Taylor-Maccoll: shock 48.962 deg, cone-surface p = 154.34 kPa.

require 'amr'

fileFmt = os.getenv("LMR_FILE_FORMAT") or "rawbinary"

config.solver_mode = "steady"
config.axisymmetric = true
config.field_format = fileFmt
config.grid_format = fileFmt
setGasModel('ideal-air.gas')
inflow = FlowState:new{p=95.84e3, T=1103.0, velx=1000.0}
-- Initial state over the cone (block 1), from CONE_INIT:
--   "rest" (default): the sg-minimal still gas, p = 5955 Pa, T = 304 K
--   "freestream": the inflow state everywhere
--   a number f in (0, 1): free-stream p and T, moving at f times the free-stream speed
local init = os.getenv("CONE_INIT") or "rest"
if init == "rest" then
   initial = FlowState:new{p=5955.0, T=304.0}
elseif init == "freestream" then
   initial = inflow
else
   initial = FlowState:new{p=95.84e3, T=1103.0, velx=tonumber(init)*1000.0}
end
print("Cone initial state: " .. init)
flowDict = {initial=initial, inflow=inflow}
-- Faces without a BC tag (the axis, the cone surface and the top) are slip walls.
bcDict = {
   inflow = InFlowBC_Supersonic:new{flowState=inflow},
   outflow = OutFlowBC_Simple:new{}
}
makeFluidBlocks(bcDict, flowDict)

-- Block AMR (read by lmr-amr adapt). Base M = 4, two levels: finest equals M = 16.
-- CONE_BS sets the cells per leaf block in each direction (default 8).
local bs = tonumber(os.getenv("CONE_BS") or "8")
config.amr = {
   enabled = true,
   mode = "block",
   max_level = 2,
   block_size = {bs, bs},
   sensor = "pressure_jump",
   f_refine = 0.1,
   f_coarsen = 0.05,
   buffer_blocks = 1,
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
