-- grid.lua: Sedov-Taylor point blast in 3D, one octant (a unit cube with the blast
-- at the corner (0,0,0)), for block AMR.
--
-- SEDOV_N cells per side (default 32: the AMR base; the uniform references use 32,
-- 64 and 128). SEDOV_SPLIT=k splits the cube into k x k x k blocks, for MPI runs
-- (which need at least as many base blocks as ranks) and thread parallelism on the
-- uniform meshes. Symmetry planes on the three faces through the blast (west,
-- south, bottom); the shock never reaches the other three.
require 'amr'

local N = tonumber(os.getenv("SEDOV_N") or "32")
local split = tonumber(os.getenv("SEDOV_SPLIT") or "1")
config.dimensions = 3
config.grid_format = os.getenv("LMR_FILE_FORMAT") or "rawbinary"

local cube = TFIVolume:new{vertices={Vector3:new{x=0, y=0, z=0}, Vector3:new{x=1, y=0, z=0},
                                     Vector3:new{x=1, y=1, z=0}, Vector3:new{x=0, y=1, z=0},
                                     Vector3:new{x=0, y=0, z=1}, Vector3:new{x=1, y=0, z=1},
                                     Vector3:new{x=1, y=1, z=1}, Vector3:new{x=0, y=1, z=1}}}
local g = StructuredGrid:new{pvolume=cube, niv=N+1, njv=N+1, nkv=N+1}
local tags = {west="SYM", south="SYM", bottom="SYM", east="OUT", north="OUT", top="OUT"}
print(string.format("Sedov grid: %d^3 cells in %d^3 blocks", N, split))
if split > 1 then
   registerFluidGridArray{grid=g, nib=split, njb=split, nkb=split, fsTag="initial", bcTags=tags}
else
   registerFluidGrid{grid=g, fsTag="initial", bcTags=tags}
end
