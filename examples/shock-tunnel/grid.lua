-- grid.lua: planar reflected shock tunnel (upper half), for block AMR.
--
--   y = 1   +-------------------+-------------------|            tube: half-height 1, x = -5 .. 5
--           |  driver (4)       |  driven (1)       | end wall   diaphragm at x = 0
--   y = 0.5 +-------------------+-------------------+--__         nozzle: throat half-height 0.25 at
--           |                   |                   |    -throat--- x = 5.8, then a 15-degree wedge to
--   y = 0   +-------------------+-------------------+--------       half-height 1 (A/A* = 4)
--
-- TUNNEL_N cells per unit length in the tube (a multiple of 16; the base is 16).
require 'amr'

local N = tonumber(os.getenv("TUNNEL_N") or "16")
local split = (os.getenv("TUNNEL_SPLIT") or "0") == "1"
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"

local Ld, Lt, yIn, yT, Lc, Rc, th = 5.0, 5.0, 0.5, 0.25, 0.8, 0.5, math.rad(15.0)
local xT = Lt + Lc
-- Contraction: a cubic with zero slope at both ends. Expansion: an arc of radius Rc, then straight.
function contraction(t)
   local s = 1 - t
   return {x=Lt + Lc*t, y=yT + (yIn - yT)*s*s*(3 - 2*s)}
end
local xa, ya = xT + Rc*math.sin(th), yT + Rc*(1 - math.cos(th))
local xe = xa + (1.0 - ya)/math.tan(th)
function expansion(t)
   local x = xT + (xe - xT)*t
   if x < xa then return {x=x, y=yT + Rc - math.sqrt(Rc*Rc - (x - xT)^2)} end
   return {x=x, y=ya + (x - xa)*math.tan(th)}
end

local function rect(x0, x1, y0, y1)
   return CoonsPatch:new{p00={x=x0, y=y0}, p10={x=x1, y=y0}, p11={x=x1, y=y1}, p01={x=x0, y=y1}}
end
local function below(path, x0, x1)
   local a, b = path(0), path(1)
   return CoonsPatch:new{south=Line:new{p0={x=x0, y=0}, p1={x=x1, y=0}},
                         north=LuaFnPath:new{luaFnName=(path == contraction) and "contraction" or "expansion"},
                         west=Line:new{p0={x=x0, y=0}, p1=a}, east=Line:new{p0={x=x1, y=0}, p1=b}}
end
local patches = {
   {s=rect(-Ld, 0, 0, yIn), ni=5*N, nj=N//2, fs="DRIVER"},
   {s=rect(-Ld, 0, yIn, 1), ni=5*N, nj=N//2, fs="DRIVER"},
   {s=rect(0, Lt, 0, yIn), ni=5*N, nj=N//2, fs="DRIVEN"},
   {s=rect(0, Lt, yIn, 1), ni=5*N, nj=N//2, fs="DRIVEN"},
   {s=below(contraction, Lt, xT), ni=N, nj=N//2, fs="DUMP"},
   {s=below(expansion, xT, xe), ni=3*N, nj=N//2, fs="DUMP", tags={east="OUTFLOW"}},
}
for _, p in ipairs(patches) do
   local g = StructuredGrid:new{psurface=p.s, niv=p.ni+1, njv=p.nj+1}
   if split then
      registerFluidGridArray{grid=g, nib=math.max(1, p.ni // 32), njb=math.max(1, p.nj // 32), fsTag=p.fs,
                             bcTags=p.tags or {}}
   else
      registerFluidGrid{grid=g, fsTag=p.fs, bcTags=p.tags or {}}
   end
end
identifyGridConnections()
