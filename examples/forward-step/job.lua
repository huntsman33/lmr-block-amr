-- job.lua: Mach 3 forward-facing step, transient, with in-loop block AMR.
--
-- Air (ideal, gamma = 1.4) at 101.325 kPa and 300 K, entering at Mach 3 into
-- a tunnel already filled with the inflow state, as in the gdtk example. The
-- solution depends only on M and gamma: times are written in units of
-- L/a_inf (STEP_TEND, default 4, with snapshots every 0.1) so that they match
-- the OpenFOAM study (normalised gas, a = 1).
require 'amr'

config.dimensions = 2
config.solver_mode = "transient"
config.field_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.grid_format = config.field_format
setGasModel('ideal-air.gas')
initial = FlowState:new{p=101.325e3, T=300.0}
local a_inf = initial.a
inflow = FlowState:new{p=101.325e3, T=300.0, velx=3.0*a_inf, vely=0.0}
local t_ref = 1.0 / a_inf   -- L / a_inf, with L = 1 m
local t_end = tonumber(os.getenv("STEP_TEND") or "4")
config.max_time = t_end * t_ref
config.dt_plot = tonumber(os.getenv("STEP_DTPLOT") or "0.1") * t_ref
-- No history cells: push the history time past the end. lmr collects garbage at every
-- history time (default every 1e-3), and on a large heap each collection takes up to a second.
config.dt_history = 10.0 * config.max_time
config.max_step = 10000000
config.cfl_value = 0.5
config.flux_calculator = "ausmdv"
config.interpolation_order = 2
print(string.format("Forward step: a_inf = %.4f m/s, t_ref = %.6e s, t_end = %g t_ref", a_inf, t_ref, t_end))

flowDict = {INFLOW = inflow}
bcDict = {
   INFLOW = InFlowBC_Supersonic:new{flowState=inflow},
   OUTFLOW = OutFlowBC_Simple:new{}
}
makeFluidBlocks(bcDict, flowDict)

-- STEP_NTASKS=n spreads the blocks over n MPI tasks (lmr-mpi-run); the default is one task per block.
-- Optional with in-loop AMR, which spreads the base blocks over however many ranks run
-- (when the mpimap does not fit them) and its leaves at every regrid.
if os.getenv("STEP_NTASKS") then
   mpiDistributeBlocks{ntasks=tonumber(os.getenv("STEP_NTASKS")), dist="load-balance"}
end

-- In-loop block AMR (base STEP_N = 40, two levels: the finest level is 160 per unit).
-- STEP_AMR=0 runs the mesh as it is.
-- STEP_SUBCYCLE=1 lets each level step with its own time step (subcycling).
config.amr = {
   enabled = (os.getenv("STEP_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("STEP_LEVELS") or "2"),
   block_size = {8, 8},
   -- STEP_RUNBS=n runs complete groups of same-level leaves as blocks of up to n cells a side (§19;
   -- default twice the leaf size in transient runs; the leaf size turns merging off).
   run_block_size = os.getenv("STEP_RUNBS") and {tonumber(os.getenv("STEP_RUNBS")), tonumber(os.getenv("STEP_RUNBS"))} or {},
   sensor = os.getenv("STEP_SENSOR") or "pressure_jump",
   f_refine = tonumber(os.getenv("STEP_FREFINE") or "0.1"),
   f_coarsen = tonumber(os.getenv("STEP_FCOARSEN") or "0.05"),
   lohner = require('amr').lohnerFromEnv("STEP"),             -- STEP_SENSOR=lohner: STEP_LOHNER_VARS etc.
   buffer_blocks = 1,
   regrid_interval = tonumber(os.getenv("STEP_REGRID") or "10"),
   subcycle = (os.getenv("STEP_SUBCYCLE") or "0") == "1",
}
