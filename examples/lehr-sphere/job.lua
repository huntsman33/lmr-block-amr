-- job.lua: sphere at Mach 3.55 in stoichiometric hydrogen-oxygen (Lehr 1972, Fig. 5), with in-loop block AMR.
--
-- 186 mm Hg, 292 K, 1892 m/s; Rogers-Schexnayder H2-O2 kinetics. The shock and the flame behind it settle
-- within about 10 body lengths; the experiment's shock shape is in lehr-shock-m355.dat.
-- LEHR_REACTING=0 freezes the chemistry (the shock then stands closer to the body).
require 'amr'

local R = 7.5e-3
config.dimensions = 2
config.axisymmetric = true
config.solver_mode = "transient"
config.field_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.grid_format = config.field_format
nsp, nmodes, gmodel = setGasModel('h2o2.gas')
local p_inf, u_inf, T_inf = 186.0/760.0*101325.0, 1892.0, 292.0
local massf = gmodel:molef2massf({H2=2/3, O2=1/3})
inflow = FlowState:new{p=p_inf, T=T_inf, velx=u_inf, massf=massf}
initial = FlowState:new{p=p_inf/5, T=T_inf, velx=0, massf=massf}
flowDict = {initial=initial, inflow=inflow}
bcDict = {inflow=InFlowBC_Supersonic:new{flowState=inflow}, outflow=OutFlowBC_Simple:new{}}
makeFluidBlocks(bcDict, flowDict)

local t_body = R/u_inf
config.reacting = (os.getenv("LEHR_REACTING") or "1") == "1"
config.reactions_file = 'h2o2.chem'
config.reaction_time_delay = tonumber(os.getenv("LEHR_DELAY") or "0")*t_body -- let the shock settle first
config.flux_calculator = os.getenv("LEHR_FLUX") or "ausmdv"
config.max_time = tonumber(os.getenv("LEHR_TEND") or "20")*t_body
config.dt_plot = config.max_time/10
config.dt_history = 10*config.max_time
config.max_step = 10000000
config.dt_init = 1.0e-10
config.cfl_value = 0.4
config.amr = {
   enabled = (os.getenv("LEHR_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("LEHR_LEVELS") or "2"),
   block_size = {8, 8},
   -- The flame is a density drop at nearly constant pressure: density_jump sees it and the shock.
   sensor = os.getenv("LEHR_SENSOR") or "density_jump",
   f_refine = tonumber(os.getenv("LEHR_FREFINE") or "0.1"),
   f_coarsen = tonumber(os.getenv("LEHR_FCOARSEN") or "0.05"),
   lohner = require('amr').lohnerFromEnv("LEHR"),  -- LEHR_SENSOR=lohner: LEHR_LOHNER_VARS etc.
   richardson = require('amr').richardsonFromEnv("LEHR"),  -- LEHR_SENSOR=richardson: LEHR_RICHARDSON_TOL etc.
   buffer_blocks = 1,
   regrid_interval = 10,
   subcycle = (os.getenv("LEHR_SUBCYCLE") or "0") == "1",
}
