-- grid.lua: half of a sphere (axisymmetric, nose radius 7.5 mm) and the gas ahead of it, for block AMR.
--
-- As gdtk's examples/lmr/2D/sphere-lehr, but with a fixed outer boundary, further out (LEHR_OUT
-- nose radii from the centre). LEHR_N cells from the outer boundary to the body (a multiple of 8; the base is
-- 32) and twice as many around it.
require 'amr'

local N = tonumber(os.getenv("LEHR_N") or "32")
local split = (os.getenv("LEHR_SPLIT") or "0") == "1"
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
config.axisymmetric = true
local R = 7.5e-3
local a, b, c = {x=0.0, y=0.0}, {x=-R, y=0.0}, {x=0.0, y=R}
local X = tonumber(os.getenv("LEHR_OUT") or "1.75")*R
local d = {{x=-X, y=0.0}, {x=-X, y=R}, {x=-X/1.5, y=2*R}, {x=0.0, y=3*R}}
local s = CoonsPatch:new{north=Line:new{p0=d[4], p1=c}, east=Arc:new{p0=b, p1=c, centre=a},
                         south=Line:new{p0=d[1], p1=b}, west=Bezier:new{points=d}}
local g = StructuredGrid:new{psurface=s, niv=N+1, njv=2*N+1}
local tags = {west="inflow", north="outflow"}
if split then
   -- LEHR_NJB overrides the number of blocks along the body (e.g. 4 for a 32-cell base on 4 MPI ranks).
   local njb = tonumber(os.getenv("LEHR_NJB") or "0")
   if njb < 1 then njb = math.max(1, N // 16) end
   registerFluidGridArray{grid=g, nib=math.max(1, N // 32), njb=njb, fsTag="initial", bcTags=tags}
else
   registerFluidGrid{grid=g, fsTag="initial", bcTags=tags}
end
identifyGridConnections()
