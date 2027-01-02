-- job.lua: a uniform Mach 2 stream through a spherical shell, carrying a faint dense ball (density +1e-6).
--
-- The mesh refines around the ball and follows it, so blocks are refined and coarsened all along its path. The exact
-- solution has uniform pressure and velocity: whatever else appears in them is an error of the mesh, its joins or the
-- regrids. The ball itself is too faint to hide any (its own numerical errors are of order 1e-12).
-- SHELL_LEVELS (2), SHELL_REGRID (10), SHELL_STEPS (700), SHELL_RUNBS (cells per run block; default twice the leaf).
require 'amr'
config.solver_mode = "transient"
config.dimensions = 3
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.field_format = config.grid_format
setGasModel('ideal-air.gas')
local p0, T0 = 1.0e5, 300.0
local a0 = FlowState:new{p=p0, T=T0}.a
local u = {x=-2.0*a0, y=0.6*a0, z=0.4*a0}
local function state(f) return FlowState:new{p=p0, T=T0/f, velx=u.x, vely=u.y, velz=u.z} end
local stream, ball = state(1.0), state(1.0 + 1.0e-6)
function initialFn(x, y, z)
   return ((x - 1.3)^2 + (y - 0.6)^2 + (z - 0.6)^2 < 0.2^2) and ball or stream
end
makeFluidBlocks({STREAM=InFlowBC_Supersonic:new{flowState=stream}}, {initial=initialFn})
config.flux_calculator = "ausmdv"
config.interpolation_order = 2
config.thermo_interpolator = "rhop" -- so that a density change leaves pressure alone
config.cfl_value = 0.4
config.max_time = 1.0
config.max_step = tonumber(os.getenv("SHELL_STEPS") or "700")
config.dt_init = 1.0e-8
config.dt_plot = 4.0e-5
config.dt_history = 10.0
local rb = tonumber(os.getenv("SHELL_RUNBS") or "8")
config.amr = {
   enabled = (os.getenv("SHELL_AMR") or "1") == "1",
   max_level = tonumber(os.getenv("SHELL_LEVELS") or "2"),
   block_size = {4, 4, 4},
   run_block_size = {rb, rb, rb},
   sensor = "density_jump", f_refine = 1.0e-7, f_coarsen = 0.5e-7, buffer_blocks = 0,
   regrid_interval = tonumber(os.getenv("SHELL_REGRID") or "10"),
}
