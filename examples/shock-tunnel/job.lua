-- job.lua: ideal-gas reflected shock tunnel with a tailored driver, transient, with in-loop block AMR.
--
-- Incident shock Mach 3 into air at 10 kPa and 300 K. The driver state comes from theory.py (p4/p1, T4/T1):
-- it expands to exactly the shocked gas's density, so there is no contact surface. Times in units of the
-- tube's half-height over a1: the shock reaches the end wall at t = 5/3, and the reservoir is steady from
-- there until the driver's reflected expansion arrives at about t = 5.6.
-- The nozzle starts at a low pressure (TUNNEL_PDUMP times p1), as a dump tank would hold it.
require 'amr'

config.dimensions = 2
config.solver_mode = "transient"
config.field_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.grid_format = config.field_format
setGasModel('ideal-air.gas')
local p1, T1 = 10.0e3, 300.0
driven = FlowState:new{p=p1, T=T1}
driver = FlowState:new{p=55.532230*p1, T=4.331449*T1}
dump = FlowState:new{p=tonumber(os.getenv("TUNNEL_PDUMP") or "0.1")*p1, T=T1}
local t_ref = 1.0/driven.a

config.max_time = tonumber(os.getenv("TUNNEL_TEND") or "5.0")*t_ref
config.dt_plot = tonumber(os.getenv("TUNNEL_DTPLOT") or "0.5")*t_ref
-- TUNNEL_DTHIST=dt (same units) records the pressure at the end wall, above the nozzle entry, every dt.
-- Off by default: the core collects garbage at every history time in runs without in-loop AMR.
local dt_hist = tonumber(os.getenv("TUNNEL_DTHIST") or "0")
config.dt_history = (dt_hist > 0) and dt_hist*t_ref or 10.0*config.max_time
config.max_step = 10000000
config.dt_init = 1.0e-9
config.cfl_value = 0.5
config.flux_calculator = os.getenv("TUNNEL_FLUX") or "ausmdv"
config.interpolation_order = 2

flowDict = {DRIVER=driver, DRIVEN=driven, DUMP=dump}
bcDict = {OUTFLOW=OutFlowBC_Simple:new{}}
makeFluidBlocks(bcDict, flowDict)
if dt_hist > 0 then setHistoryPoint{x=4.999, y=0.75} end

config.amr = {
   enabled = (os.getenv("TUNNEL_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("TUNNEL_LEVELS") or "3"),
   block_size = {8, 8},
   sensor = os.getenv("TUNNEL_SENSOR") or "pressure_jump",
   f_refine = tonumber(os.getenv("TUNNEL_FREFINE") or "0.05"),
   f_coarsen = tonumber(os.getenv("TUNNEL_FCOARSEN") or "0.025"),
   lohner = require('amr').lohnerFromEnv("TUNNEL"),  -- TUNNEL_SENSOR=lohner: TUNNEL_LOHNER_VARS etc.
   richardson = require('amr').richardsonFromEnv("TUNNEL"),  -- TUNNEL_SENSOR=richardson: TUNNEL_RICHARDSON_TOL etc.
   buffer_blocks = 1,
   regrid_interval = 10,
   subcycle = (os.getenv("TUNNEL_SUBCYCLE") or "0") == "1",
}
