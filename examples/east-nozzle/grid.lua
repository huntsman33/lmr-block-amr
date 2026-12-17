-- grid.lua: the end of NASA Ames's EAST shock tube with its two-dimensional nozzle, for block AMR.
--
-- Geometry from gdtk's examples/lmr/2D/nozzle-sharma (P. Jacobs; Sharma et al. 1993), here with the end of
-- the shock tube as well, so that the shock reflects and starts the nozzle. Upper half; lengths in metres.
-- EAST_F scales the cell counts (1: the base mesh, whole 8 x 8 leaves in every patch).
require 'amr'
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.dimensions = 2

-- Geometry of shock tube and nozzle region
Rtube = 0.050
Xa = -0.150  -- inlet for simulation domain
Xb = -0.025  -- start of contraction for nozzle
             -- nozzle throat at x=0
Xc = 0.083   -- nozzle exit
Xd = 0.150   -- domain outlet is further along the shock tube

function y(x)
   -- Nozzle profile, units are metres.
   local n = x/0.0254
   return 0.0032*(1.0+n*n)
end

function xypath0(t)
   -- Parametric path with 0<=t<=1.
   local x = Xb*(1.0-t) + 0.0*t
   return {x=x, y=y(x)}
end

function xypath1(t)
   -- Parametric path with 0<=t<=1.
   local x = 0.0*(1.0-t) + Xc*t
   return {x=x, y=y(x)}
end

-- For node numbering, see PJ's notebook page 75, 2021-11-19
-- We build the domain in stages, starting with the nozzle.
b0 = {x=Xb-0.002, y=0.0}
b2 = {x=Xb, y=y(Xb)}; print("b2=", b2.x, b2.y)
b1 = {x=b0.x, y=0.5*b2.y}
g0 = {x=0.0, y=0.0}
g2 = {x=0.0, y=y(0.0)}; print("g2=", g2.x, g2.y)
c0 = {x=0.095, y=0.0}
c2 = {x=Xc, y=y(Xc)}; print("c2=", c2.x, c2.y)
c1 = {x=c0.x, y=0.5*c2.y}
c3 = {x=Xc, y=Rtube}
--
nozzle_inlet = Bezier:new{points={b0, b1, b2}}
nozzle_exit = Bezier:new{points={c0, c1, c2}}
nozzle_profile0 = LuaFnPath:new{luaFnName="xypath0"}
nozzle_profile1 = LuaFnPath:new{luaFnName="xypath1"}
nozzle_throat = Line:new{p0=g0, p1=g2}
nozzle_axis0 = Line:new{p0=b0, p1=g0}
nozzle_axis1 = Line:new{p0=g0, p1=c0}
quad0 = CoonsPatch:new{north=nozzle_profile0, east=nozzle_throat,
		       south=nozzle_axis0, west=nozzle_inlet}
quad1 = CoonsPatch:new{north=nozzle_profile1, east=nozzle_exit,
		       south=nozzle_axis1, west=nozzle_throat}
--
-- The downstream-end of shock tube.
a0 = {x=Xa, y=0.0}
e1 = {x=0.67*b2.x+0.33*Xa, y=b2.y+0.010}
a2 = {x=Xa, y=e1.y}
e2 = {x=0.33*b2.x+0.67*Xa, y=e1.y}
a3 = {x=Xa, y=Rtube}
b3 = {x=b2.x, y=Rtube}
--
tube_axis = Line:new{p0=a0, p1=b0}
tube_mid = Bezier:new{points={a2, e2, e1, b2}}
tube_wall = Line:new{p0=a3, p1=b3}
inlet0 = Line:new{p0=a0, p1=a2}
inlet1 = Line:new{p0=a2, p1=a3}
tube_end = Line:new{p0=b2, p1=b3}
--
quad2 = CoonsPatch:new{north=tube_mid, east=nozzle_inlet,
                       south=tube_axis, west=inlet0}
quad3 = CoonsPatch:new{north=tube_wall, east=tube_end,
                       south=tube_mid, west=inlet1}
--
-- Downstream from the nozzle exit.
d0 = {x=Xd, y=0.0}
d2 = {x=Xd, y=0.5*c2.y+0.5*c3.y}
d3 = {x=Xd, y=Rtube}
f1 = {x=0.67*c2.x+0.33*d2.x, y=d2.y}
f2 = {x=0.33*c2.x+0.67*d2.x, y=d2.y}
--
downstream_axis = Line:new{p0=c0, p1=d0}
downstream_mid = Bezier:new{points={c2, f1, f2, d2}}
downstream_wall = Line:new{p0=c3, p1=d3}
nozzle_end = Line:new{p0=c2, p1=c3}
outlet0 = Line:new{p0=d0, p1=d2}
outlet1 = Line:new{p0=d2, p1=d3}
--
quad4 = CoonsPatch:new{north=downstream_mid, east=outlet0,
                       south=downstream_axis, west=nozzle_exit}
quad5 = CoonsPatch:new{north=downstream_wall, east=outlet1,
                       south=downstream_mid, west=nozzle_end}
--
-- Grid
local F = math.tointeger(tonumber(os.getenv("EAST_F") or "1"))
local split = (os.getenv("EAST_SPLIT") or "0") == "1"
local cfx0 = RobertsFunction:new{end0=false, end1=true, beta=1.2}
local cfx1 = RobertsFunction:new{end0=true, end1=false, beta=1.1}
local cfy3 = RobertsFunction:new{end0=true, end1=false, beta=1.2}
local patches = {
   {s=quad0, ni=24, nj=8, cf={north=cfx0, south=cfx0}},             -- nozzle inlet to the throat
   {s=quad1, ni=64, nj=8, cf={north=cfx1, south=cfx1}},             -- throat to the nozzle exit
   {s=quad2, ni=40, nj=8, tags={west="inflow"}},                    -- tube, ahead of the nozzle
   {s=quad3, ni=40, nj=16, cf={east=cfy3}, tags={west="inflow"}},   -- tube, up to its wall
   {s=quad4, ni=16, nj=8, tags={east="outflow"}},                   -- beyond the exit
   {s=quad5, ni=16, nj=8, tags={east="outflow"}},
}
for _, p in ipairs(patches) do
   local ni, nj = p.ni*F, p.nj*F
   local g = StructuredGrid:new{psurface=p.s, niv=ni+1, njv=nj+1, cfList=p.cf or {}}
   if split then
      registerFluidGridArray{grid=g, nib=math.max(1, ni // 32), njb=math.max(1, nj // 32), fsTag="initial", bcTags=p.tags or {}}
   else
      registerFluidGrid{grid=g, fsTag="initial", bcTags=p.tags or {}}
   end
end
identifyGridConnections()
