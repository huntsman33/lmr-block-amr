-- job.lua: laminar flat plate at Mach 2.9 with block AMR: the boundary layer against a similarity solution.
--
-- Conditions and solver settings follow gdtk's examples/lmr/2D/laminar-flat-plate (Poggie et al. 2014):
-- 604.5 m/s, 2.303 kPa, 108.1 K, wall at 269.5 K, constant Prandtl number 0.71. similarity.dat is that
-- example's self-similar profile at x = 0.28 m (bloxide): wall shear 6.7514 Pa, heat flux 123.9 W/m^2.
-- The pressure is uniform through the layer, so the sensor includes velocity_jump.
--   PLATE_MODE=transient (default): marches from the free stream until the layer is steady
--   PLATE_MODE=steady: Newton-Krylov (on these meshes it falls into a limit cycle, with or without AMR)
require 'amr'

local mode = os.getenv("PLATE_MODE") or "transient"
config.solver_mode = mode
config.dimensions = 2
config.field_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.grid_format = config.field_format
config.flux_calculator = "ldfss2"
config.viscous = true
config.extrema_clipping = false
config.epsilon_van_albada = 1e-3
config.thermo_interpolator = "rhop"

setGasModel('ideal-air.gas')
inflow = FlowState:new{p=2.303e3, T=108.1, velx=604.5}
flowDict = {INFLOW = inflow}
bcDict = {
   WALL = WallBC_NoSlip_FixedT:new{Twall=269.5, group="wall"},
   INFLOW = InFlowBC_Supersonic:new{flowState=inflow},
   OUTFLOW = OutFlowBC_Simple:new{}
}
makeFluidBlocks(bcDict, flowDict)

config.amr = {
   enabled = (os.getenv("PLATE_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("PLATE_LEVELS") or "2"),
   block_size = {8, 8},
   -- PLATE_RUNBS=n runs complete groups of same-level leaves as blocks of up to n cells a side (§19;
   -- default twice the leaf size in transient runs; the leaf size turns merging off).
   run_block_size = os.getenv("PLATE_RUNBS") and {tonumber(os.getenv("PLATE_RUNBS")), tonumber(os.getenv("PLATE_RUNBS"))} or {},
   sensor = os.getenv("PLATE_SENSOR") or "velocity_jump",
   f_refine = tonumber(os.getenv("PLATE_FREFINE") or "0.02"),
   f_coarsen = tonumber(os.getenv("PLATE_FCOARSEN") or "0.01"),
   lohner = require('amr').lohnerFromEnv("PLATE"),  -- PLATE_SENSOR=lohner: PLATE_LOHNER_VARS etc.
   richardson = require('amr').richardsonFromEnv("PLATE"),  -- PLATE_SENSOR=richardson: PLATE_RICHARDSON_TOL etc.
   buffer_blocks = 1,
   regrid_interval = (mode == "transient") and 10 or 0,
   steady_cycles = (mode == "steady") and tonumber(os.getenv("PLATE_CYCLES") or "0") or 0,
   steady_drop = tonumber(os.getenv("PLATE_DROP") or "0"),
   subcycle = (os.getenv("PLATE_SUBCYCLE") or "0") == "1",
}

if mode == "transient" then
   config.max_time = tonumber(os.getenv("PLATE_TEND") or "6")*0.2956/604.5  -- in plate lengths of free stream
   config.dt_plot = config.max_time/6
   config.dt_history = 10*config.max_time
   config.max_step = 10000000
   config.dt_init = 1.0e-9
   config.cfl_value = 0.5
else
   NewtonKrylovGlobalConfig{
      number_of_steps_for_setting_reference_residuals = 0,
      max_newton_steps = tonumber(os.getenv("PLATE_STEPS") or "3000"),
      stop_on_relative_residual = tonumber(os.getenv("PLATE_STOP") or "1.0e-8"),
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
