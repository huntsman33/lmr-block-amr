-- job.lua: Hakkinen et al.'s (1959) shock / laminar boundary-layer interaction with block AMR.
--
-- The condition of their Figure 6b: Mach 2, pf/p0 = 1.4, Re at the shock 2.96e5, adiabatic plate. The shock
-- separates the layer; hakkinen-cf.dat and hakkinen-p.dat hold the measured skin friction and wall pressure.
-- SWBLI_MODE=transient (default) or steady.
require 'amr'

local mode = os.getenv("SWBLI_MODE") or "transient"
config.solver_mode = mode
config.dimensions = 2
config.field_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.grid_format = config.field_format
setGasModel('ideal-air.gas')
local p_inf, u_inf, T_inf, L2 = 6205.0, 514.0, 164.4, 90.0e-3
inflow = FlowState:new{p=p_inf, velx=u_inf, T=T_inf}
flowDict = {initial=inflow}
bcDict = {
   inflow = InFlowBC_Supersonic:new{flowState=inflow},
   outflow = OutFlowBC_Simple:new{},
   noslipwall = WallBC_NoSlip_Adiabatic:new{},
}
makeFluidBlocks(bcDict, flowDict)

config.viscous = true
config.flux_calculator = "ausmdv"
config.interpolation_order = 2
config.amr = {
   enabled = (os.getenv("SWBLI_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("SWBLI_LEVELS") or "3"),
   block_size = {8, 8},
   -- SWBLI_RUNBS=n runs complete groups of same-level leaves as blocks of up to n cells a side (§19;
   -- default twice the leaf size in transient runs; the leaf size turns merging off).
   run_block_size = os.getenv("SWBLI_RUNBS") and {tonumber(os.getenv("SWBLI_RUNBS")), tonumber(os.getenv("SWBLI_RUNBS"))} or {},
   sensor = os.getenv("SWBLI_SENSOR") or "pressure_jump+velocity_jump",
   f_refine = tonumber(os.getenv("SWBLI_FREFINE") or "0.03"),
   f_coarsen = tonumber(os.getenv("SWBLI_FCOARSEN") or "0.015"),
   lohner = require('amr').lohnerFromEnv("SWBLI"),  -- SWBLI_SENSOR=lohner: SWBLI_LOHNER_VARS etc.
   richardson = require('amr').richardsonFromEnv("SWBLI"),  -- SWBLI_SENSOR=richardson: SWBLI_RICHARDSON_TOL etc.
   buffer_blocks = 1,
   regrid_interval = (mode == "transient") and 10 or 0,
   steady_cycles = (mode == "steady") and tonumber(os.getenv("SWBLI_CYCLES") or "0") or 0,
   steady_drop = tonumber(os.getenv("SWBLI_DROP") or "0"),
   subcycle = (os.getenv("SWBLI_SUBCYCLE") or "0") == "1",
}
if mode == "transient" then
   config.max_time = tonumber(os.getenv("SWBLI_TEND") or "12")*L2/u_inf  -- in flow lengths; the bubble still grows at 5
   config.dt_plot = config.max_time/12
   config.dt_history = 10*config.max_time
   config.max_step = 10000000
   config.dt_init = 1.0e-9
   config.cfl_value = 0.5
else
   config.extrema_clipping = false
   config.epsilon_van_albada = 1.0e-3
   config.thermo_interpolator = "rhop"
   NewtonKrylovGlobalConfig{
      number_of_steps_for_setting_reference_residuals = 0,
      max_newton_steps = tonumber(os.getenv("SWBLI_STEPS") or "3000"),
      stop_on_relative_residual = tonumber(os.getenv("SWBLI_STOP") or "1.0e-7"),
      number_of_phases = 1,
      inviscid_cfl_only = true,
      use_line_search = false,
      use_physicality_check = true,
      max_linear_solver_iterations = 60,
      max_linear_solver_restarts = 0,
      use_scaling = true,
      frechet_derivative_perturbation = 1.0e-30,
      use_preconditioner = true,
      preconditioner_perturbation = 1.0e-30,
      preconditioner = "ilu",
      ilu_fill = 0,
      total_snapshots = 2,
      steps_between_snapshots = 200,
      steps_between_diagnostics = 1,
   }
   NewtonKrylovPhase:new{
      residual_interpolation_order = 2,
      jacobian_interpolation_order = 2,
      frozen_preconditioner = true,
      frozen_limiter_for_jacobian = false,
      use_adaptive_preconditioner = false,
      steps_between_preconditioner_update = 10,
      linear_solve_tolerance = 0.01,
      use_auto_cfl = true,
      threshold_relative_residual_for_cfl_growth = 0.1,
      start_cfl = 2.0,
      max_cfl = 1.0e4,
      auto_cfl_exponent = 0.8
   }
end
