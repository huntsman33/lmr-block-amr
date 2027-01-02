-- job.lua: Sedov-Taylor point blast in 3D, one octant, transient, with in-loop block AMR.
--
-- Energy E = 1 (the full sphere; the octant holds E/8) is released at the corner of a
-- unit cube of gas at rest (rho0 = 1, p0 = 1e-3, gamma = 1.4, gas constant 1e-3, so
-- T0 = 1). It starts as high pressure in a corner cube of side a = 0.0625 (2 base
-- cells at 32 per side), the same physical block on every mesh. The spherical shock
-- reaches R = 0.7827 at t = 0.5. Same case as the OpenFOAM study's sedovBlast3DAMR.
--
-- Environment: SEDOV_AMR (1: AMR, 0: fixed mesh), SEDOV_LEVELS (2), SEDOV_FREFINE
-- (0.1), SEDOV_FCOARSEN (0.05), SEDOV_REGRID (10), SEDOV_BS (4: cells per leaf side;
-- 8 refines a shell about twice as thick for the same accuracy),
-- SEDOV_CFL (0.5), SEDOV_TEND (0.5), SEDOV_DTPLOT (0.05), SEDOV_FLUX (ausmdv),
-- SEDOV_SUBCYCLE (0; 1: each level steps with its own time step), SEDOV_TRANSFER (how a
-- regrid fills new leaves: linear-across, the default in 3D, or linear or inject).
require 'amr'

config.solver_mode = "transient"
config.dimensions = 3
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.field_format = config.grid_format
setGasModel('ideal-sedov.gas')

local E, rho0, p0, gamma, Rgas, a = 1.0, 1.0, 1.0e-3, 1.4, 1.0e-3, 0.0625
local pIn = (gamma - 1) * (E / 8) / a^3 + p0

function blast(x, y, z)
   local p = (x < a and y < a and z < a) and pIn or p0
   return FlowState:new{p=p, T=p/(rho0*Rgas), velx=0.0, vely=0.0, velz=0.0}
end

flowDict = {initial=blast}
bcDict = {SYM = WallBC_WithSlip:new{}, OUT = OutFlowBC_SimpleExtrapolate:new{}}
makeFluidBlocks(bcDict, flowDict)

-- With a gas constant of 1e-3 the blast starts at T = 2e5 and its core grows hotter:
-- lift lmr's default flow-state limit (5e4 K), which would flag those cells as bad.
config.flowstate_limits_max_temp = 1.0e9

config.flux_calculator = os.getenv("SEDOV_FLUX") or "ausmdv"
config.interpolation_order = 2
config.cfl_value = tonumber(os.getenv("SEDOV_CFL") or "0.5")
config.max_time = tonumber(os.getenv("SEDOV_TEND") or "0.5")
config.max_step = 10000000
config.dt_init = 1.0e-7
-- lmr's default dt_max (1e-3) would cap the step for most of the run (0.5 time units):
-- let the CFL condition alone set it.
config.dt_max = 1.0
config.dt_plot = tonumber(os.getenv("SEDOV_DTPLOT") or "0.05")
-- No history cells: push the history time past the end. lmr collects garbage at every
-- history time (default every 1e-3), and on a large heap each collection takes up to a second.
config.dt_history = 10.0 * config.max_time

local bs = tonumber(os.getenv("SEDOV_BS") or "4")
config.amr = {
   enabled = (os.getenv("SEDOV_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("SEDOV_LEVELS") or "2"),
   block_size = {bs, bs, bs},
   -- SEDOV_RUNBS=n runs complete groups of same-level leaves as blocks of up to n cells a side (§19;
   -- default twice the leaf size in transient runs; the leaf size turns merging off).
   run_block_size = os.getenv("SEDOV_RUNBS") and {tonumber(os.getenv("SEDOV_RUNBS")), tonumber(os.getenv("SEDOV_RUNBS")), tonumber(os.getenv("SEDOV_RUNBS"))} or {},
   sensor = "pressure_jump",
   transfer = os.getenv("SEDOV_TRANSFER") or "",
   f_refine = tonumber(os.getenv("SEDOV_FREFINE") or "0.1"),
   f_coarsen = tonumber(os.getenv("SEDOV_FCOARSEN") or "0.05"),
   buffer_blocks = 1,
   regrid_interval = tonumber(os.getenv("SEDOV_REGRID") or "10"),
   subcycle = (os.getenv("SEDOV_SUBCYCLE") or "0") == "1",
}
