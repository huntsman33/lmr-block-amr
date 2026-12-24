-- job.lua: double Mach reflection of a Mach 10 shock from a 30-degree wedge, with in-loop block AMR.
--
-- Air (ideal, gamma = 1.4) at 100 kPa and 300 K. The solution depends only on the shock Mach number and
-- gamma, so times are in units of L/a0 (a0: sound speed ahead of the shock) and the classic end time
-- is t = 0.2. The top boundary follows the incident shock (top-bc.lua).
require 'amr'

config.dimensions = 2
config.solver_mode = "transient"
config.field_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.grid_format = config.field_format
setGasModel('ideal-air.gas')

local g, Ms = 1.4, 10.0
local p0, T0 = 100.0e3, 300.0
ahead = FlowState:new{p=p0, T=T0}
local a0 = ahead.a
-- Behind the shock (Rankine-Hugoniot); the shock runs down and to the right, 60 degrees to the wedge.
local pr = 1 + 2*g/(g+1)*(Ms*Ms - 1)
local rr = (g+1)*Ms*Ms/((g-1)*Ms*Ms + 2)
local up = Ms*a0*(1 - 1/rr)
local ux, uy = up*math.cos(math.pi/6), -up*math.sin(math.pi/6)
behind = FlowState:new{p=p0*pr, T=T0*pr/rr, velx=ux, vely=uy}

-- The states and the shock speed, for top-bc.lua.
local f = assert(io.open("shock-states.lua", "w"))
f:write(string.format("return {a0=%.17g, Ms=%.17g, p0=%.17g, T0=%.17g, p1=%.17g, T1=%.17g, ux=%.17g, uy=%.17g}\n",
                      a0, Ms, p0, T0, p0*pr, T0*pr/rr, ux, uy))
f:close()

local function initial(x, y, z)
   if x < 1/6 + y/math.sqrt(3) then return behind else return ahead end
end

local t_ref = 1.0/a0
local t_end = tonumber(os.getenv("DMR_TEND") or "0.2")
config.max_time = t_end*t_ref
config.dt_plot = tonumber(os.getenv("DMR_DTPLOT") or "0.05")*t_ref
config.dt_history = 10.0*config.max_time -- no history cells (see the forward step)
config.max_step = 10000000
config.dt_init = 1.0e-9
config.cfl_value = tonumber(os.getenv("DMR_CFL") or "0.5")
config.flux_calculator = os.getenv("DMR_FLUX") or "ausmdv"
config.interpolation_order = 2

flowDict = {INITIAL = initial}
bcDict = {
   POSTSHOCK = InFlowBC_Supersonic:new{flowState=behind},
   TOP = UserDefinedGhostCellBC:new{fileName="top-bc.lua"},
   OUTFLOW = OutFlowBC_Simple:new{}
}
makeFluidBlocks(bcDict, flowDict)

-- In-loop block AMR: base DMR_N = 48, DMR_LEVELS levels (3: finest 384 per unit).
config.amr = {
   enabled = (os.getenv("DMR_AMR") or "1") == "1",
   mode = "block",
   max_level = tonumber(os.getenv("DMR_LEVELS") or "3"),
   block_size = {8, 8},
   -- DMR_RUNBS=n runs complete groups of same-level leaves as blocks of up to n cells a side (§19;
   -- default twice the leaf size in transient runs; the leaf size turns merging off).
   run_block_size = os.getenv("DMR_RUNBS") and {tonumber(os.getenv("DMR_RUNBS")), tonumber(os.getenv("DMR_RUNBS"))} or {},
   sensor = os.getenv("DMR_SENSOR") or "density_jump",
   f_refine = tonumber(os.getenv("DMR_FREFINE") or "0.05"),
   f_coarsen = tonumber(os.getenv("DMR_FCOARSEN") or "0.025"),
   lohner = require('amr').lohnerFromEnv("DMR"),              -- DMR_SENSOR=lohner: DMR_LOHNER_VARS etc.
   richardson = require('amr').richardsonFromEnv("DMR"),  -- DMR_SENSOR=richardson: DMR_RICHARDSON_TOL etc.
   buffer_blocks = 1,
   regrid_interval = tonumber(os.getenv("DMR_REGRID") or "10"),
   subcycle = (os.getenv("DMR_SUBCYCLE") or "0") == "1",
}
