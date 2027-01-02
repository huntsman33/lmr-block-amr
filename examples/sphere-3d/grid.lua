-- grid.lua: one octant of the flow over a sphere in three dimensions, in curved blocks (an equiangular cubed sphere).
--
-- The sphere has a radius of 10 mm and its centre at the origin; the flow comes from +x, so the stagnation point is
-- (R, 0, 0). Three patches, around the x, y and z axes, meet along the line through (1,1,1) with rotated index
-- directions. i runs outward from the sphere, j and k from the patch's axis towards the other two. No patch is
-- aligned with the flow, which is axisymmetric: the mesh's own imprint shows as a variation around the x axis.
--
-- SPHERE_N     cells along j and k of each patch (default 8: 16 over the quarter circle); 2N cells outward
-- SPHERE_SPLIT k: each patch in k x k blocks over the sphere (default 1)
-- SPHERE_RSPLIT k: and k blocks outward (default 1)
require 'amr' -- records the volumes, so that refined wall vertices are put on the sphere

local N = tonumber(os.getenv("SPHERE_N") or "8")
local split = tonumber(os.getenv("SPHERE_SPLIT") or "1")
local rsplit = tonumber(os.getenv("SPHERE_RSPLIT") or "1")
config.dimensions = 3
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
local R = 0.01

-- The point at (r, s, t) of patch p. The outer boundary, 1.5 R from the centre on the axis and 2.2 R at 90 degrees,
-- leaves free stream all round the bow shock.
local function place(p, r, s, t)
   local a, b = math.tan(s * math.pi / 4), math.tan(t * math.pi / 4)
   local h = 1 / math.sqrt(1 + a * a + b * b)
   local e = {}
   e[p] = h; e[p % 3 + 1] = h * a; e[(p + 1) % 3 + 1] = h * b
   local outer = 1.5 + 0.7 * (1 - e[1])^2
   local radius = R * (1 + r * (outer - 1))
   return {x=radius * e[1], y=radius * e[2], z=radius * e[3]}
end

-- What lies on each patch's sides of its own axis: symmetry planes y = 0 and z = 0, and the outflow plane x = 0.
local sides = {{south="symmetry", bottom="symmetry"}, {south="symmetry", bottom="outflow"}, {south="outflow", bottom="symmetry"}}
for p = 1, 3 do
   for ib = 0, rsplit - 1 do for jb = 0, split - 1 do for kb = 0, split - 1 do
      local name = string.format("sphere_%d_%d_%d_%d", p, ib, jb, kb)
      _G[name] = function(r, s, t) return place(p, (ib + r) / rsplit, (jb + s) / split, (kb + t) / split) end
      local tags = {}
      if ib == 0 then tags.west = "sphere" end
      if ib == rsplit - 1 then tags.east = "inflow" end
      if jb == 0 then tags.south = sides[p].south end
      if kb == 0 then tags.bottom = sides[p].bottom end
      registerFluidGrid{
         grid = StructuredGrid:new{pvolume=LuaFnVolume:new{luaFnName=name},
                                   niv=2*N // rsplit + 1, njv=N // split + 1, nkv=N // split + 1},
         fsTag = "initial", bcTags = tags
      }
   end end end
end
identifyGridConnections()
print(string.format("Sphere grid: 3 x %d x %d x %d cells in %d blocks", 2*N, N, N, 3*rsplit*split^2))
