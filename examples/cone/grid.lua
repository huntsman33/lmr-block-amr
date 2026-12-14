-- grid.lua: Mach 1.5 flow over a 20-degree cone (axisymmetric), structured grid for block AMR.
--
-- Geometry of examples/lmr/2D/sharp-cone-20-degrees/sg-minimal. CONE_M scales
-- the cells: block 0 (upstream of the cone) has 2M x 8M cells and block 1 (over
-- the cone) 6M x 8M. The AMR base is M = 4; the uniform references are 4, 8, 16.

local M = tonumber(os.getenv("CONE_M") or "4")
-- Must match job.lua, which reads these grids.
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
print(string.format("Cone grid: M = %d, blocks of %dx%d and %dx%d cells.", M, 2*M, 8*M, 6*M, 8*M))

a0 = {x=0.0, y=0.0};     a1 = {x=0.0, y=1.0}
b0 = {x=0.2, y=0.0};     b1 = {x=0.2, y=1.0}
c0 = {x=1.0, y=0.29118}; c1 = {x=1.0, y=1.0}

quad0 = CoonsPatch:new{p00=a0, p10=b0, p11=b1, p01=a1}
quad1 = AOPatch:new{p00=b0, p10=c0, p11=c1, p01=b1}

registerFluidGrid{
   grid = StructuredGrid:new{psurface=quad0, niv=2*M+1, njv=8*M+1},
   fsTag = "inflow",
   bcTags = {west="inflow"}
}
registerFluidGrid{
   grid = StructuredGrid:new{psurface=quad1, niv=6*M+1, njv=8*M+1},
   fsTag = "initial",
   bcTags = {east="outflow"}
}
identifyGridConnections()
