-- grid.lua: Mach 3 forward-facing step (Woodward & Colella 1984), for block AMR.
--
-- Tunnel 3 long and 1 high, step 0.2 high from x = 0.6 (lengths in units of L = 1 m).
-- STEP_N cells per unit length, the same in x and y. Three patches:
--
--    a2-----b2-----------------c2
--    |  1   |        2         |   0: below the step face, in front of it
--    a1-----b1-----------------c1  1: above it
--    |  0   |   (step)             2: above the step, to the outflow
--    a0-----b0
--
-- STEP_SPLIT=1 splits each patch into blocks of about 32 x 32 cells (STEP_SPLIT_CELLS), for thread
-- parallelism on the uniform meshes. The AMR base keeps one block per patch:
-- the runtime tiles it into leaves itself.
require 'amr'

local N = tonumber(os.getenv("STEP_N") or "40")
local split = (os.getenv("STEP_SPLIT") or "0") == "1"
local splitCells = tonumber(os.getenv("STEP_SPLIT_CELLS") or "32")
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"

a0 = {x=0.0, y=0.0}; a1 = {x=0.0, y=0.2}; a2 = {x=0.0, y=1.0}
b0 = {x=0.6, y=0.0}; b1 = {x=0.6, y=0.2}; b2 = {x=0.6, y=1.0}
c1 = {x=3.0, y=0.2}; c2 = {x=3.0, y=1.0}
local patches = {
   CoonsPatch:new{p00=a0, p10=b0, p11=b1, p01=a1},
   CoonsPatch:new{p00=a1, p10=b1, p11=b2, p01=a2},
   CoonsPatch:new{p00=b1, p10=c1, p11=c2, p01=b2},
}
local sizes = {{0.6, 0.2}, {0.6, 0.8}, {2.4, 0.8}}
local tags = {{west="INFLOW"}, {west="INFLOW"}, {east="OUTFLOW"}}
print(string.format("Forward step grid: %d cells per unit", N))
for p = 1, 3 do
   local ni, nj = math.floor(sizes[p][1]*N + 0.5), math.floor(sizes[p][2]*N + 0.5)
   local g = StructuredGrid:new{psurface=patches[p], niv=ni+1, njv=nj+1}
   if split then
      registerFluidGridArray{grid=g, nib=math.max(1, ni // splitCells), njb=math.max(1, nj // splitCells),
                             fsTag="INFLOW", bcTags=tags[p]}
   else
      registerFluidGrid{grid=g, fsTag="INFLOW", bcTags=tags[p]}
   end
end
identifyGridConnections()
