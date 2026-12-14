-- grid.lua: quarter annulus (1 <= r <= 2) in two blocks split at 45 degrees.
-- Inner and outer boundaries are circular arcs: a test of curved-boundary snapping.
require 'amr'
config.grid_format = "gziptext"
local function pt(r, deg) return Vector3:new{x=r*math.cos(math.rad(deg)), y=r*math.sin(math.rad(deg))} end
local o = Vector3:new{x=0.0, y=0.0}
local quads = {}
for b = 0, 1 do
   local a0, a1 = 45*b, 45*(b+1)
   -- i runs outward, j along the arcs (increasing angle): right-handed cells.
   -- West is the inner wall (r = 1), east the outer arc (r = 2).
   quads[b] = CoonsPatch:new{
      west = Arc:new{p0=pt(1, a0), p1=pt(1, a1), centre=o},
      east = Arc:new{p0=pt(2, a0), p1=pt(2, a1), centre=o},
      south = Line:new{p0=pt(1, a0), p1=pt(2, a0)},
      north = Line:new{p0=pt(1, a1), p1=pt(2, a1)}}
   registerFluidGrid{grid=StructuredGrid:new{psurface=quads[b], niv=17, njv=17}, fsTag="initial"}
end
identifyGridConnections()
