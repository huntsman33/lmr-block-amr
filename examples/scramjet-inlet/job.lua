-- job.lua: planar two-ramp scramjet inlet at Mach 6, with block AMR; marched in time or steady (Newton-Krylov).
--
-- Ideal air at 1 kPa and 220 K. On-design: both ramp shocks meet the cowl lip and the cowl shock is
-- cancelled at the shoulder, so oblique-shock theory gives the whole flow (theory.py).
--   INLET_MODE=transient (default): starts from the free stream and regrids as the shocks form
--   INLET_MODE=steady: adapts in the loop after each convergence (INLET_CYCLES); stalls from 32 cells on
require 'amr'

local mode = os.getenv("INLET_MODE") or "transient"
config.solver_mode = mode
config.dimensions = 2
config.field_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.grid_format = config.field_format
setGasModel('ideal-air.gas')
inflow = FlowState:new{p=1.0e3, T=220.0}
inflow = FlowState:new{p=1.0e3, T=220.0, velx=6.0*inflow.a}
local a_inf = inflow.a

flowDict = {INFLOW = inflow}
bcDict = {INFLOW = InFlowBC_Supersonic:new{flowState=inflow}, OUTFLOW = OutFlowBC_Simple:new{}}
makeFluidBlocks(bcDict, flowDict)

local cycles = tonumber(os.getenv("INLET_CYCLES") or "0")
config.amr = {
   enabled = (os.getenv("INLET_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("INLET_LEVELS") or "3"),
   block_size = {8, 8},
   sensor = os.getenv("INLET_SENSOR") or "pressure_jump",
   f_refine = tonumber(os.getenv("INLET_FREFINE") or "0.1"),
   f_coarsen = tonumber(os.getenv("INLET_FCOARSEN") or "0.05"),
   lohner = require('amr').lohnerFromEnv("INLET"),  -- INLET_SENSOR=lohner: INLET_LOHNER_VARS etc.
   richardson = require('amr').richardsonFromEnv("INLET"),  -- INLET_SENSOR=richardson: INLET_RICHARDSON_TOL etc.
   buffer_blocks = 1,
   regrid_interval = (mode == "transient") and 10 or 0,
   steady_cycles = (mode == "steady") and cycles or 0,
   steady_drop = tonumber(os.getenv("INLET_DROP") or "0"),
   subcycle = (os.getenv("INLET_SUBCYCLE") or "0") == "1",
}

config.flux_calculator = os.getenv("INLET_FLUX") or "ausmdv"
config.interpolation_order = 2
if mode == "transient" then
   config.max_time = tonumber(os.getenv("INLET_TEND") or "2.5")/a_inf
   config.dt_plot = config.max_time/5
   config.dt_history = 10*config.max_time
   config.max_step = 10000000
   config.dt_init = 1.0e-9
   config.cfl_value = 0.5
else
   config.extrema_clipping = false
   config.epsilon_van_albada = 1.0e-6  -- see the wedge example
   config.thermo_interpolator = "rhop"
   NewtonKrylovGlobalConfig{
      number_of_steps_for_setting_reference_residuals = 0,
      max_newton_steps = tonumber(os.getenv("INLET_STEPS") or "1500"),
      stop_on_relative_residual = tonumber(os.getenv("INLET_STOP") or "1.0e-8"),
      number_of_phases = 1,
      inviscid_cfl_only = true,
      use_line_search = false,
      use_physicality_check = true,
      use_scaling = true,
      max_linear_solver_iterations = 50,
      max_linear_solver_restarts = 0,
      frechet_derivative_perturbation = 1.0e-50,
      use_preconditioner = true,
      preconditioner = "ilu",
      ilu_fill = 0,
      total_snapshots = 3,
      steps_between_snapshots = 50,
      steps_between_diagnostics = 1,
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
      auto_cfl_exponent = 1.0,
   }
end
