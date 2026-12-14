-- grid.lua: Mach 6 argon over a sphere (axisymmetric), structured grid for block AMR.
--
-- Geometry of a CFD course tutorial (sphere radius 10 mm, centre at
-- x = 10 mm, nose at the origin). One block: i runs from the curved inflow
-- boundary (west) to the sphere (east), j from the axis (south) to the outflow
-- (north). SPHERE_N scales the cells: 3N x 4N (the tutorial's 60 x 80 is about
-- N = 20). The AMR base is N = 8; the uniform references are 8, 16, 32.
require 'amr'   -- records the surface so that refined sphere-wall vertices are snapped to the arc

local N = tonumber(os.getenv("SPHERE_N") or "8")
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"
print(string.format("Sphere grid: N = %d, %d x %d cells.", N, 3*N, 4*N))

ctr = Vector3:new{x=0.01, y=0.0}
a = Vector3:new{x=0.0, y=0.0}
b = Vector3:new{x=0.01, y=0.01}
c = Vector3:new{x=0.01, y=0.02}
d = Vector3:new{x=-0.003, y=0.0}
dc = Vector3:new{x=-0.003, y=0.01} -- Bezier control points of the inflow boundary
cd = Vector3:new{x=0.003, y=0.015}

east = Arc:new{p0=a, p1=b, centre=ctr}          -- sphere surface
north = Line:new{p0=c, p1=b}                    -- outflow
west = Bezier:new{points={d, dc, cd, c}}        -- inflow
south = Line:new{p0=d, p1=a}                    -- axis

patch = CoonsPatch:new{north=north, east=east, south=south, west=west}
registerFluidGrid{
   grid = StructuredGrid:new{psurface=patch, niv=3*N+1, njv=4*N+1},
   fsTag = "initial",
   bcTags = {west="inflow", north="outflow"}
}
identifyGridConnections()
