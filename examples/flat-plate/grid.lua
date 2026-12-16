-- grid.lua: laminar flat plate at Mach 2.9, for block AMR.
--
-- The plate starts at x = 0 and is 0.2956 m long; a short stretch of free stream leads up to it.
-- PLATE_NY cells up (a multiple of 8; the base is 24), growing away from the wall by a constant ratio
-- that keeps the same stretching when the mesh is refined; PLATE_NX along the plate (base 96).
require 'amr'

local ny = tonumber(os.getenv("PLATE_NY") or "24")
local nx = tonumber(os.getenv("PLATE_NX") or "96")
local split = (os.getenv("PLATE_SPLIT") or "0") == "1"
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
local L, H = 0.2956, 0.080
-- y = H (exp(c s) - 1)/(exp(c) - 1): c from the first cell of the 24-cell base, 0.15 mm.
local c = 5.0
do
   local lo, hi = 0.1, 20.0
   for i = 1, 200 do
      c = 0.5*(lo + hi)
      if H*(math.exp(c/24) - 1)/(math.exp(c) - 1) > 0.15e-3 then lo = c else hi = c end
   end
end
function stretched(t) return (math.exp(c*t) - 1)/(math.exp(c) - 1) end
local cf = LuaFnClustering:new{luaFnName="stretched"}
local Lf = L/12
local parts = {
   {x0=-Lf, x1=0.0, ni=nx//12, tags={west="INFLOW", north="INFLOW"}},
   {x0=0.0, x1=L, ni=nx, tags={south="WALL", north="INFLOW", east="OUTFLOW"}},
}
for _, p in ipairs(parts) do
   local s = CoonsPatch:new{p00={x=p.x0, y=0}, p10={x=p.x1, y=0}, p11={x=p.x1, y=H}, p01={x=p.x0, y=H}}
   local g = StructuredGrid:new{psurface=s, niv=p.ni+1, njv=ny+1, cfList={east=cf, west=cf}}
   if split then
      registerFluidGridArray{grid=g, nib=math.max(1, p.ni // 32), njb=math.max(1, ny // 32), fsTag="INFLOW", bcTags=p.tags}
   else
      registerFluidGrid{grid=g, fsTag="INFLOW", bcTags=p.tags}
   end
end
identifyGridConnections()
