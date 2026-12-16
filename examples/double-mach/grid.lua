-- grid.lua: double Mach reflection (Woodward & Colella 1984), for block AMR.
--
-- The wedge lies along y = 0 from x = 1/6; the shock starts at its tip at 60 degrees to it. Domain
-- 1/6 + 3 long and 1 high (units of L = 1 m). DMR_N cells per unit length: a multiple of 48, so that
-- both patches hold whole 8 x 8 leaves. DMR_SPLIT=1 splits the mesh into blocks of about
-- 32 x 32 cells for thread parallelism on uniform meshes.
require 'amr'

local N = tonumber(os.getenv("DMR_N") or "48")
local split = (os.getenv("DMR_SPLIT") or "0") == "1"
local splitCells = tonumber(os.getenv("DMR_SPLIT_CELLS") or "32")
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"

local x0, x1 = 1.0/6.0, 1.0/6.0 + 3.0
local patches = {
   {x0=0.0, x1=x0, tags={west="POSTSHOCK", south="POSTSHOCK", north="TOP"}},
   {x0=x0, x1=x1, tags={east="OUTFLOW", north="TOP"}},
}
for _, p in ipairs(patches) do
   local ni, nj = math.floor((p.x1 - p.x0)*N + 0.5), N
   local s = CoonsPatch:new{p00={x=p.x0, y=0.0}, p10={x=p.x1, y=0.0}, p11={x=p.x1, y=1.0}, p01={x=p.x0, y=1.0}}
   local g = StructuredGrid:new{psurface=s, niv=ni+1, njv=nj+1}
   if split then
      registerFluidGridArray{grid=g, nib=math.max(1, ni // splitCells), njb=math.max(1, nj // splitCells),
                             fsTag="INITIAL", bcTags=p.tags}
   else
      registerFluidGrid{grid=g, fsTag="INITIAL", bcTags=p.tags}
   end
end
identifyGridConnections()
