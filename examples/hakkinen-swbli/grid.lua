-- grid.lua: Hakkinen et al.'s (1959) shock / laminar boundary-layer interaction, for block AMR.
--
-- Geometry from gdtk's examples/lmr/2D/flat-plate-hakkinen-swbli (P. Jacobs, R. Gollan): a 3.09-degree shock
-- generator above a flat plate that starts at x = 0. Cells cluster towards the plate only: AMR finds the
-- shocks. SWBLI_NY cells up (a multiple of 8; the base is 32), SWBLI_NY/2 per 10 mm along.
require 'amr'

config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
local nj = math.tointeger(tonumber(os.getenv("SWBLI_NY") or "32"))
local split = (os.getenv("SWBLI_SPLIT") or "0") == "1"
local mm = 1.0e-3
local L1, H1, L2, L3 = 10*mm, 37.36*mm, 90*mm, 67*mm
local ta = math.tan(math.rad(3.09))
local function P(x, y) return {x=x, y=y} end
local xs = {-L1, 0.0, L3, L2}
local top = {H1, H1 - L1*ta, H1 - (L1 + L3)*ta, H1}
local cf = RobertsFunction:new{end0=true, end1=false, beta=tonumber(os.getenv("SWBLI_BETA") or "1.02")}
local nx = {nj//4, 7*nj//4, nj//2}
local tags = {{west="inflow"}, {south="noslipwall"}, {south="noslipwall", east="outflow"}}
for p = 1, 3 do
   local s = CoonsPatch:new{p00=P(xs[p], 0), p10=P(xs[p+1], 0), p11=P(xs[p+1], top[p+1]), p01=P(xs[p], top[p])}
   local g = StructuredGrid:new{psurface=s, niv=nx[p]+1, njv=nj+1, cfList={east=cf, west=cf}}
   if split then
      registerFluidGridArray{grid=g, nib=math.max(1, nx[p] // 32), njb=math.max(1, nj // 32), fsTag="initial", bcTags=tags[p]}
   else
      registerFluidGrid{grid=g, fsTag="initial", bcTags=tags[p]}
   end
end
identifyGridConnections()
