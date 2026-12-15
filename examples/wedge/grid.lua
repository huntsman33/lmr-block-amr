-- grid.lua: Mach 3 flow over a 15-degree wedge, structured grid for block AMR.
--
-- Same geometry as examples/lmr/2D/wedge (Ghia et al. 2010, AIAA code
-- verification case), but kept as two structured blocks so that lmr-amr can
-- refine them. WEDGE_N sets the cells per unit length in each direction
-- (default 32): the AMR base uses 32, the uniform references 32, 64 and 128.

local N = tonumber(os.getenv("WEDGE_N") or "32")
-- Must match job.lua, which reads these grids.
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
print(string.format("Wedge grid: %d x %d cells in each of two blocks.", N, N))

L = 1.0
theta = math.rad(15.0)
dy = L * math.tan(theta)

p0 = Vector3:new{x=-L,  y=0.0}
p1 = Vector3:new{x=0.0, y=0.0}
p2 = Vector3:new{x=L,   y=dy}
p3 = Vector3:new{x=L,   y=L}
p4 = Vector3:new{x=0.0, y=L}
p5 = Vector3:new{x=-L,  y=L}

-- Upstream of the wedge apex, and over the wedge.
quad0 = CoonsPatch:new{p00=p0, p10=p1, p11=p4, p01=p5}
quad1 = CoonsPatch:new{p00=p1, p10=p2, p11=p3, p01=p4}

-- WEDGE_SPLIT=k splits each patch into k x k blocks (for MPI runs, which need at least as
-- many base blocks as ranks); the default keeps one block per patch.
local split = tonumber(os.getenv("WEDGE_SPLIT") or "1")
local function register(quad, tags)
   local g = StructuredGrid:new{psurface=quad, niv=N+1, njv=N+1}
   if split > 1 then
      registerFluidGridArray{grid=g, nib=split, njb=split, fsTag="initial", bcTags=tags}
   else
      registerFluidGrid{grid=g, fsTag="initial", bcTags=tags}
   end
end
register(quad0, {west="inflow", north="outflow", south="wall"})
register(quad1, {east="outflow", north="outflow", south="wall"})
identifyGridConnections()
