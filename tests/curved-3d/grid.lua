-- grid.lua: one octant of a spherical shell (1 <= r <= 2) in three curved blocks: an equiangular cubed sphere.
--
-- Block 0 surrounds the x axis, 1 the y axis, 2 the z axis. i runs outward; j and k run from the axis towards the other
-- two. The blocks meet with rotated index directions, and all three along the line through (1,1,1).
-- SHELL_N cells per block and direction (default 8).
require 'amr'
config.dimensions = 3
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
local N = tonumber(os.getenv("SHELL_N") or "8")

local function direction(s, t)
   local a, b = math.tan(s * math.pi / 4), math.tan(t * math.pi / 4)
   local h = math.sqrt(1 + a * a + b * b)
   return 1 / h, a / h, b / h
end
function shell0(r, s, t) local a, b, c = direction(s, t); local R = 1 + r; return {x=R*a, y=R*b, z=R*c} end
function shell1(r, s, t) local a, b, c = direction(s, t); local R = 1 + r; return {x=R*c, y=R*a, z=R*b} end
function shell2(r, s, t) local a, b, c = direction(s, t); local R = 1 + r; return {x=R*b, y=R*c, z=R*a} end

for b = 0, 2 do
   registerFluidGrid{
      grid = StructuredGrid:new{pvolume=LuaFnVolume:new{luaFnName="shell"..b}, niv=N+1, njv=N+1, nkv=N+1},
      fsTag = "initial",
      bcTags = {west="STREAM", east="STREAM", south="STREAM", bottom="STREAM"}
   }
end
identifyGridConnections()
