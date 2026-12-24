-- job.lua: the Powers-Aslam oblique detonation, run to steady state in time, with in-loop block AMR.
--
-- Mach 3 at 45 degrees; one irreversible reaction A -> B (two-species ideal gas, gamma = 6/5) that starts
-- behind the shock. The steady flow has an exact solution everywhere (validate.py).
require 'amr'

config.dimensions = 2
config.solver_mode = "transient"
config.field_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.grid_format = config.field_format
setGasModel('powers-aslam-gas-model.lua')
initial = FlowState:new{p=28.7e3, T=300.0, massf={A=1.0, B=0.0}}
inflow = FlowState:new{p=86.1e3, T=300.0, velx=964.302, massf={A=1.0, B=0.0}}
flowDict = {initial=initial, inflow=inflow}
bcDict = {inflow=InFlowBC_Supersonic:new{flowState=inflow}, outflow=OutFlowBC_Simple:new{}}
makeFluidBlocks(bcDict, flowDict)

config.reacting = true
config.reactions_file = "powers-aslam-gas-model.lua"
config.flux_calculator = "ausmdv"
config.max_time = tonumber(os.getenv("ODW_TEND") or "2.0e-2")
config.max_step = 10000000
config.dt_init = 1.0e-7
config.dt_plot = config.max_time/4
config.dt_history = 10*config.max_time
config.cfl_value = 0.5
config.amr = {
   enabled = (os.getenv("ODW_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("ODW_LEVELS") or "2"),
   block_size = {8, 8},
   sensor = os.getenv("ODW_SENSOR") or "pressure_jump",
   f_refine = tonumber(os.getenv("ODW_FREFINE") or "0.1"),
   f_coarsen = tonumber(os.getenv("ODW_FCOARSEN") or "0.05"),
   lohner = require('amr').lohnerFromEnv("ODW"),  -- ODW_SENSOR=lohner: ODW_LOHNER_VARS etc.
   richardson = require('amr').richardsonFromEnv("ODW"),  -- ODW_SENSOR=richardson: ODW_RICHARDSON_TOL etc.
   buffer_blocks = 1,
   regrid_interval = 10,
   subcycle = (os.getenv("ODW_SUBCYCLE") or "0") == "1",
}
