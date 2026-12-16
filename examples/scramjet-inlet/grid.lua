-- grid.lua: planar two-ramp scramjet inlet at its design point, for block AMR.
--
-- Lengths in units of the capture height H = 1 m (theory.py gives the corner points).
--
--   y = 1  a1---b1--------k1------lip===========s1=====e1     ===: cowl (the rest is free stream)
--          | 0 |    1     |   2    |     3      |  4   |
--          a0---b0__      |        |          __s0-----e0     shoulder at s0
--                   --ramp 1--k0--ramp 2--p0--
--
-- INLET_N cells across the height (a multiple of 8; the base is 16).
require 'amr'

local N = tonumber(os.getenv("INLET_N") or "16")
local split = (os.getenv("INLET_SPLIT") or "0") == "1"
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
local g = dofile("theory-geometry.lua")
local k, lip, s = g.kink, g.lip, g.shoulder
-- Where the line down from the lip meets ramp 2.
local f = (lip.x - k.x)/(s.x - k.x)
local p0 = {x=lip.x, y=k.y + f*(s.y - k.y)}

local bottom = {{x=-0.25, y=0.0}, {x=0.0, y=0.0}, k, p0, s, {x=s.x + 0.8, y=s.y}}
local nx = {0.5, 2.5, 2.0, 1.5, 2.0}   -- cells along each patch, in units of N
for p = 1, 5 do
   local a, b = bottom[p], bottom[p+1]
   local surf = CoonsPatch:new{p00=a, p10=b, p11={x=b.x, y=1.0}, p01={x=a.x, y=1.0}}
   local ni, nj = math.floor(nx[p]*N + 0.5), N
   local tags = {}
   if p == 1 then tags.west = "INFLOW" end
   if p == 5 then tags.east = "OUTFLOW" end
   if p <= 3 then tags.north = "INFLOW" end  -- free stream up to the cowl lip
   local grid = StructuredGrid:new{psurface=surf, niv=ni+1, njv=nj+1}
   if split then
      registerFluidGridArray{grid=grid, nib=math.max(1, ni // 32), njb=math.max(1, nj // 32),
                             fsTag="INFLOW", bcTags=tags}
   else
      registerFluidGrid{grid=grid, fsTag="INFLOW", bcTags=tags}
   end
end
identifyGridConnections()
