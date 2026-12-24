-- job.lua: EAST shock tube and nozzle, two-temperature nitrogen, transient, with in-loop block AMR.
--
-- Fill 150 torr, 300 K; the incident shock (2.6 km/s) enters at the left with the equilibrium state behind it
-- (shocked.py), reflects from the end wall, and the hot gas starts the nozzle. Sharma et al. (1993) measured
-- the vibrational temperature along the nozzle (sharma-tvib.dat).
require 'amr'

config.dimensions = 2
config.solver_mode = "transient"
config.field_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.grid_format = config.field_format
setGasModel("two-temp-n2.gas")
config.reacting = true
config.reactions_file = "chem.chem"
config.energy_exchange_file = "VT-relaxation-time-selection.kin"
initial = FlowState:new{p=19998.4, T=300.0, T_modes=300.0}
inflow = FlowState:new{p=1.30621e6, T=2994.99, T_modes=2994.99, velx=2202.60}
flowDict = {initial=initial, inflow=inflow}
bcDict = {inflow=InFlowBC_Supersonic:new{flowState=inflow}, outflow=OutFlowBC_Simple:new{}}
makeFluidBlocks(bcDict, flowDict)

config.flux_calculator = os.getenv("EAST_FLUX") or "ausmdv"
config.max_time = tonumber(os.getenv("EAST_TEND") or "200")*1.0e-6
config.dt_plot = tonumber(os.getenv("EAST_DTPLOT") or "20")*1.0e-6
config.dt_history = 10*config.max_time
config.max_step = 10000000
config.cfl_value = 0.4
-- The reactor for two-temperature gases takes its relaxation rate at the start of each of its substeps and does
-- not see it change, so a step longer than about the relaxation time (0.1 us behind the reflected shock) diverges,
-- with or without AMR and whatever errTol says. Coarse meshes need this limit; fine ones are below it anyway.
-- gdtk fixed the reactor in f2d979c (2026-12-19); the limit stays because the README's results were made with it.
config.dt_max = 4.0e-8
config.dt_init = 1.0e-9
config.amr = {
   enabled = (os.getenv("EAST_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("EAST_LEVELS") or "2"),
   block_size = {8, 8},
   sensor = os.getenv("EAST_SENSOR") or "pressure_jump",
   f_refine = tonumber(os.getenv("EAST_FREFINE") or "0.03"),  -- 0.1 leaves the smooth flow at the throat coarse
   f_coarsen = tonumber(os.getenv("EAST_FCOARSEN") or "0.015"),
   lohner = require('amr').lohnerFromEnv("EAST"),             -- EAST_SENSOR=lohner: EAST_LOHNER_VARS etc.
   richardson = require('amr').richardsonFromEnv("EAST"),  -- EAST_SENSOR=richardson: EAST_RICHARDSON_TOL etc.
   buffer_blocks = 1,
   regrid_interval = 10,
   subcycle = (os.getenv("EAST_SUBCYCLE") or "0") == "1",
}
