-- job.lua: still air in the quarter annulus; only the geometry matters for this test.
require 'amr'
config.solver_mode = "steady"
config.field_format = "gziptext"
config.grid_format = "gziptext"
setGasModel('ideal-air.gas')
flowDict = {initial = FlowState:new{p=100.0e3, T=300.0}}
makeFluidBlocks({}, flowDict)
config.amr = {enabled=true, max_level=2, block_size={8, 8}}
NewtonKrylovGlobalConfig{max_newton_steps=2, number_of_phases=1, total_snapshots=2}
NewtonKrylovPhase:new{}
