-- grid.lua: the Powers-Aslam oblique detonation (2006), for block AMR.
--
-- The wedge surface is the streamline that makes the detonation straight at 45 degrees (analytic.lua,
-- from gdtk's examples/lmr/2D/oblique-detonation-wave). ODW_N cells along and up (a multiple of 64).
require 'amr'

local N = tonumber(os.getenv("ODW_N") or "64")
local split = (os.getenv("ODW_SPLIT") or "0") == "1"
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
local xmin, xmax, ymax = -0.25, 1.75, 2.0
dofile("analytic.lua")
myWallFn = create_wall_function(0.0, xmax)
local c = myWallFn(1.0)
local function P(x, y) return {x=x, y=y} end
local patch0 = CoonsPatch:new{p00=P(xmin, 0), p10=P(0, 0), p11=P(0, ymax), p01=P(xmin, ymax)}
local patch1 = CoonsPatch:new{south=LuaFnPath:new{luaFnName="myWallFn"}, north=Line:new{p0=P(0, ymax), p1=P(xmax, ymax)},
                              west=Line:new{p0=P(0, 0), p1=P(0, ymax)}, east=Line:new{p0=P(c.x, c.y), p1=P(xmax, ymax)}}
for _, p in ipairs{{s=patch0, ni=N//8, tags={west="inflow", north="outflow"}},
                   {s=patch1, ni=7*N//8, tags={east="outflow", north="outflow"}}} do
   local g = StructuredGrid:new{psurface=p.s, niv=p.ni+1, njv=N+1}
   if split then
      registerFluidGridArray{grid=g, nib=math.max(1, p.ni // 32), njb=math.max(1, N // 32), fsTag="initial", bcTags=p.tags}
   else
      registerFluidGrid{grid=g, fsTag="initial", bcTags=p.tags}
   end
end
identifyGridConnections()
