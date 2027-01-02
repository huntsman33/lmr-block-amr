-- job.lua: Mach 6 argon over a sphere in 3D, run in time to a steady state, with in-loop block AMR.
--
-- The gas and flow of ../sphere, which solves the same flow as axisymmetric. Impulsive start: free stream
-- everywhere. Inviscid, so the exact solution has known values at the stagnation point, along the whole
-- sphere (entropy) and in every cell (total enthalpy): see validate.py.
--
-- Environment: SPHERE_AMR (1; 0: fixed mesh), SPHERE_LEVELS (2), SPHERE_FREFINE (0.1), SPHERE_FCOARSEN (a quarter of it),
-- SPHERE_SENSOR (pressure_jump), SPHERE_BS (4: cells per leaf side), SPHERE_RUNBS (default twice that), SPHERE_BUFFER (0),
-- SPHERE_REGRID (20), SPHERE_TEND (body radii that the free stream travels: 20), SPHERE_CFL (0.5), SPHERE_FLUX (ausmdv).
require 'amr'

config.solver_mode = "transient"
config.dimensions = 3
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.field_format = config.grid_format
setGasModel('ideal-argon.gas')

local function env(name, default) return tonumber(os.getenv("SPHERE_" .. name) or default) end
local R, pInf, TInf, MInf = 0.01, 10.0e3, 300.0, 6.0
local uInf = MInf * FlowState:new{p=pInf, T=TInf}.a
local stream = FlowState:new{p=pInf, T=TInf, velx=-uInf}
makeFluidBlocks({sphere = WallBC_WithSlip:new{}, symmetry = WallBC_WithSlip:new{},
                 inflow = InFlowBC_Supersonic:new{flowState=stream}, outflow = OutFlowBC_SimpleExtrapolate:new{}},
                {initial = stream})

config.flux_calculator = os.getenv("SPHERE_FLUX") or "ausmdv"
config.interpolation_order = 2
config.extrema_clipping = false
config.epsilon_van_albada = 1.0e-6
config.cfl_value = env("CFL", 0.5)
config.max_time = env("TEND", 20) * R / uInf
config.max_step = 10000000
config.dt_init = 1.0e-10
config.dt_plot = config.max_time / 4
config.dt_history = 10.0 * config.max_time -- no history cells (the core collects garbage at every history time)

-- In smooth flow the jump between cells halves when they are refined, so with f_coarsen at half of f_refine a leaf can go
-- back and forth at every regrid, and the subsonic nose rings: keep it well below.
local bs, f = env("BS", 4), env("FREFINE", 0.1)
local rb = env("RUNBS", 2 * bs)
config.amr = {
   enabled = env("AMR", 1) == 1,
   max_level = env("LEVELS", 2),
   block_size = {bs, bs, bs},
   run_block_size = {rb, rb, rb},
   sensor = os.getenv("SPHERE_SENSOR") or "pressure_jump",
   transfer = os.getenv("SPHERE_TRANSFER") or "",
   f_refine = f,
   f_coarsen = env("FCOARSEN", 0.25 * f),
   buffer_blocks = env("BUFFER", 0),
   regrid_interval = env("REGRID", 20),
}
