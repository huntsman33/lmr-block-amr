-- amr.lua: prep-time support for block-structured AMR in Eilmer 5 (lmr).
--
-- Usage, in the job file given to `lmr prep-sim`:
--
--    require 'amr'
--    config.amr = {
--       enabled = true,
--       mode = "block",            -- tree of structured blocks; "cell" is reserved
--       max_level = 2,             -- levels above the base blocks
--       block_size = {16, 16},     -- cells per leaf; each base block must hold a whole number of leaves
--       run_block_size = {32, 32}, -- optional: run complete groups of same-level leaves as one block of up
--                                  -- to this size (block_size times a power of two; default: twice
--                                  -- block_size in transient runs; block_size, no merging, in steady ones)
--       sensor = "pressure_jump",  -- or "density_jump", "velocity_jump", "lohner", "richardson",
                                  -- or several joined by "+"
--       f_refine = 0.1,            -- refine a block if any cell's sensor exceeds this
--       f_coarsen = 0.05,          -- coarsen a family if every cell's sensor is below this
--       lohner = {variables = {"rho", "p"}, refine = 0.8, coarsen = 0.2, filter = 0.01},
--                                  -- Löhner's error estimator (0 to 1): its variables ("rho", "p", "T",
--                                  -- "vel", "tv") and its own thresholds; missing entries take these defaults
--       richardson = {tolerance = 4e-5, coarsen = 0.5, order = 2, gate = 0},
--                                  -- Richardson's estimate of the local truncation error (transient runs without
--                                  -- subcycling, block_size >= 8): the error a block may make per step of the
--                                  -- base mesh, as a share of the local state; a family is coarsened once the
--                                  -- coarser mesh would make less than coarsen times it. With a gate
--                                  -- (e.g. 0.02) it counts only where density, pressure or velocity change
--                                  -- by more than that between neighbouring cells
--       exact_start = true,        -- transient runs: the first refined mesh takes its state from the block's
--                                  -- initial function, not from the base mesh's cells (false: from the cells)
--       buffer_blocks = 1,
--       protect_patches = {},      -- BC groups or types never refined; "wall" means any wall
--       max_blocks = 100000,
--    }
--
-- Prep then writes lmrsim/amr/amr.json, which `lmr-amr adapt` reads.
-- See src/lmr/amr/EILMER_PATCH_AMR.md §7 for the full schema.
--
-- Stage A note: this module needs no change to prepsim.lua.
--  * H1: config.amr becomes settable because configOptionsHidden (a global)
--    gets an 'amr' entry here.
--  * H2 (stand-in): the job file runs before prep calls the global
--    buildRuntimeConfigFiles(), so wrapping that function here lets us
--    validate the settings and write amr.json. Stage B replaces this with
--    the planned one-line hook in prepsim.lua.

local amr = {}

local lmrconfig = require 'lmrconfig'

amr.defaults = {
   enabled = false,
   mode = "block",
   max_level = 2,
   block_size = {16, 16, 16},
   run_block_size = {},    -- cells per run block (block_size times a power of two); empty: twice block_size in
                           -- transient runs, block_size (no merging) in steady ones
   sensor = "pressure_jump",
   f_refine = 0.1,
   f_coarsen = 0.05,
   lohner = {variables = {"rho", "p"}, refine = 0.8, coarsen = 0.2, filter = 0.01},
   richardson = {tolerance = 4.0e-5, coarsen = 0.5, order = 2, gate = 0},
   regrid_interval = 10,   -- transient runs: steps between regrids (0: none)
   steady_cycles = 0,      -- steady (NK) runs: adaptation cycles in the loop (0: adapt offline with lmr-amr)
   steady_drop = 0.0,      -- steady: also regrid once the relative residual has fallen this much since the last regrid
   joins = "conservative",
   grid_order = 3,
   transfer = "",          -- refined cells: "linear" (limited slopes, none across block edges), "linear-across" (across
                           -- them too, in the loop) or "inject"; default: linear-across in 3D, linear in 2D
   exact_start = true,     -- transient runs: evaluate initial functions on the cells of the first refined mesh
   buffer_blocks = 1,
   protect_patches = {},
   max_blocks = 100000,
   subcycle = false,       -- transient: let levels step with their own time step where it pays
   balance = {enabled = true, by_group = true}, -- MPI: spread leaves by cost (cells + coarse-fine work), not by count; with subcycling, group by group
}

local knownSensors = {pressure_jump = true, density_jump = true, velocity_jump = true, lohner = true, richardson = true}
local lohnerVariables = {rho = true, p = true, T = true, vel = true, tv = true}

-- H1: make config.amr a legal setting.
if configOptionsHidden and configOptionsHidden.amr == nil then
   configOptionsHidden.amr = {enabled = false}
end

local function withDefaults(user)
   local t = {}
   for k, v in pairs(amr.defaults) do t[k] = v end
   for k, v in pairs(user or {}) do
      if amr.defaults[k] == nil then
         error(string.format("config.amr: unknown setting '%s'", tostring(k)), 3)
      end
      t[k] = v
   end
   return t
end

-- Löhner settings from the environment, for studies: PREFIX_LOHNER_VARS (e.g. "rho,p,tv"),
-- PREFIX_LOHNER_REFINE and PREFIX_LOHNER_COARSEN. nil (the defaults) if none is set.
function amr.lohnerFromEnv(prefix)
   local vars = os.getenv(prefix .. "_LOHNER_VARS")
   local r, c = os.getenv(prefix .. "_LOHNER_REFINE"), os.getenv(prefix .. "_LOHNER_COARSEN")
   if not (vars or r or c) then return nil end
   local t = {}
   if vars then
      t.variables = {}
      for v in string.gmatch(vars, "[^,]+") do t.variables[#t.variables + 1] = v end
   end
   if r then t.refine = tonumber(r) end
   if c then t.coarsen = tonumber(c) end
   return t
end

-- Richardson settings from the environment, for studies: PREFIX_RICHARDSON_TOL, _COARSEN, _ORDER and _GATE.
function amr.richardsonFromEnv(prefix)
   local t = {tolerance = tonumber(os.getenv(prefix .. "_RICHARDSON_TOL") or ""),
              coarsen = tonumber(os.getenv(prefix .. "_RICHARDSON_COARSEN") or ""),
              order = tonumber(os.getenv(prefix .. "_RICHARDSON_ORDER") or ""),
              gate = tonumber(os.getenv(prefix .. "_RICHARDSON_GATE") or "")}
   return next(t) and t or nil
end

function amr.settings()
   return withDefaults(config.amr)
end

-- Check the settings against the blocks that prep has built.
function amr.check(s)
   if s.mode ~= "block" then
      error(string.format('config.amr.mode = "%s": only "block" is implemented.', tostring(s.mode)))
   end
   -- One sensor, or several joined by "+" (a cell's value is then the largest of theirs).
   for name in string.gmatch(tostring(s.sensor) .. "+", "([^+]*)%+") do
      if not knownSensors[name] then
         error(string.format('config.amr.sensor = "%s": "%s" is not implemented.', tostring(s.sensor), name))
      end
   end
   if not (s.f_coarsen < s.f_refine) then
      error("config.amr: f_coarsen must be below f_refine.")
   end
   -- Löhner settings: fill in what the job leaves out.
   local l = {}
   for k, v in pairs(amr.defaults.lohner) do l[k] = v end
   for k, v in pairs(s.lohner or {}) do
      if amr.defaults.lohner[k] == nil then
         error(string.format("config.amr.lohner: unknown setting '%s'", tostring(k)))
      end
      l[k] = v
   end
   if type(l.variables) ~= "table" or #l.variables == 0 then
      error("config.amr.lohner.variables must list at least one variable.")
   end
   for _, v in ipairs(l.variables) do
      if not lohnerVariables[v] then
         error(string.format('config.amr.lohner.variables: "%s" is not one of rho, p, T, vel, tv.', tostring(v)))
      end
   end
   if not (0 <= l.coarsen and l.coarsen < l.refine and l.refine <= 1) then
      error("config.amr.lohner: need 0 <= coarsen < refine <= 1.")
   end
   s.lohner = l
   -- Richardson settings, the same way.
   local r = {}
   for k, v in pairs(amr.defaults.richardson) do r[k] = v end
   for k, v in pairs(s.richardson or {}) do
      if amr.defaults.richardson[k] == nil then
         error(string.format("config.amr.richardson: unknown setting '%s'", tostring(k)))
      end
      r[k] = v
   end
   if not (r.tolerance > 0 and r.order >= 0 and 0 <= r.coarsen and r.coarsen < 2^r.order) then
      error("config.amr.richardson: need tolerance > 0, order >= 0 and 0 <= coarsen < 2^order.")
   end
   if not (r.gate >= 0) then error("config.amr.richardson.gate must not be negative.") end
   s.richardson = r
   if string.find("+" .. s.sensor .. "+", "+richardson+", 1, true) then
      if config.solver_mode == "steady" then error('config.amr: the "richardson" sensor needs a transient run.') end
      if s.subcycle then error('config.amr: the "richardson" sensor does not work with subcycle = true yet.') end
      for d = 1, config.dimensions do
         if (s.block_size[d] or s.block_size[#s.block_size]) < 8 then
            error('config.amr: the "richardson" sensor needs block_size of at least 8 (its coarse copies hold half).')
         end
      end
   end
   local dims = config.dimensions
   if s.transfer == "" then s.transfer = (dims == 3) and "linear-across" or "linear" end
   if s.transfer ~= "linear" and s.transfer ~= "linear-across" and s.transfer ~= "inject" then
      error(string.format('config.amr.transfer = "%s": need "linear", "linear-across" or "inject".', tostring(s.transfer)))
   end
   local bs = s.block_size
   for d = 1, dims do
      local n = bs[d] or bs[#bs]
      if n < 2 or n % 2 ~= 0 then
         error(string.format("config.amr.block_size[%d] = %s must be even and at least 2.", d, tostring(n)))
      end
   end
   local rbs = s.run_block_size
   if #rbs == 0 and config.solver_mode ~= "steady" then
      -- Transient runs merge by default: complete groups of 2^d same-level leaves run as one block
      -- (EILMER_PATCH_AMR.md section 19). run_block_size = block_size turns merging off.
      rbs = {}
      for d = 1, dims do rbs[d] = 2 * (bs[d] or bs[#bs]) end
      s.run_block_size = rbs
   end
   if #rbs > 0 then
      local m
      for d = 1, dims do
         local n, r = bs[d] or bs[#bs], rbs[d] or rbs[#rbs]
         local k = 0
         while n * 2^k < r do k = k + 1 end
         if n * 2^k ~= r or (m and k ~= m) then
            error(string.format("config.amr.run_block_size[%d] = %s must be block_size times one power of two " ..
                                "(the same in every direction).", d, tostring(r)))
         end
         m = k
      end
   end
   for _, blk in ipairs(fluidBlocks or {}) do
      if blk.gridMetadata.type ~= "structured_grid" then
         error(string.format("config.amr: block %d is unstructured; Stage A adapts structured blocks only.", blk.id))
      end
      local nc = {blk.nic, blk.njc, blk.nkc}
      for d = 1, dims do
         local n = bs[d] or bs[#bs]
         if nc[d] % n ~= 0 then
            error(string.format("config.amr: block %d has %d cells in direction %d, " ..
                                "not a whole number of block_size %d.", blk.id, nc[d], d, n))
         end
      end
   end
end

local function jsonValue(v)
   if type(v) == "table" then
      local parts = {}
      if #v > 0 then
         for _, x in ipairs(v) do parts[#parts+1] = jsonValue(x) end
         return "[" .. table.concat(parts, ", ") .. "]"
      end
      local keys = {}
      for k in pairs(v) do keys[#keys+1] = k end
      table.sort(keys)
      if #keys == 0 then return "[]" end
      for _, k in ipairs(keys) do parts[#parts+1] = string.format('"%s": %s', k, jsonValue(v[k])) end
      return "{" .. table.concat(parts, ", ") .. "}"
   elseif type(v) == "string" then
      return string.format('"%s"', v)
   elseif type(v) == "number" then
      if math.type(v) == "integer" then return string.format("%d", v) end
      return string.format("%.18e", v)
   else
      return tostring(v)
   end
end

-- History points given by place: remember the place itself. Prep turns it into a base cell,
-- but a refined mesh can come closer to it (regrid.d moves the point after every regrid).
amr._historyPoints = {}

if type(setHistoryPoint) == "function" and type(historyCells) == "table" and not amr._hpWrapped then
   local setHistoryPointWithoutAMR = setHistoryPoint
   setHistoryPoint = function(args)
      setHistoryPointWithoutAMR(args)
      if args.x then amr._historyPoints[#historyCells] = {args.x, args.y, args.z or 0.0} end
   end
   amr._hpWrapped = true
end

function amr.writeConfig(s)
   local dir = lmrconfig.lmrCfg["config-directory"] .. "/amr"
   os.execute("mkdir -p " .. dir)
   local fileName = dir .. "/amr.json"
   local f = assert(io.open(fileName, "w"))
   local bs = {}
   for d = 1, 3 do bs[d] = math.tointeger(s.block_size[d] or s.block_size[#s.block_size]) end
   s.block_size = bs
   if historyCells and #historyCells > 0 then
      s.history_points = {}
      for i = 1, #historyCells do s.history_points[i] = amr._historyPoints[i] or {} end
   end
   f:write(jsonValue(s) .. "\n")
   f:close()
   print("AMR settings written to " .. fileName)
end

function amr.prep()
   local s = amr.settings()
   if not s.enabled then return end
   amr.check(s)
   amr.writeConfig(s)
end

-- Curved-boundary data for snapping refined vertices (EILMER_PATCH_AMR.md §4.1, option (b)).
--
-- When this module is required from the grid script given to `lmr prep-grid`,
-- it remembers how each StructuredGrid was built from a parametric surface.
-- After prep writes the grids, it rebuilds each such grid 2^snap_level times
-- finer with the same surface and clustering, and writes that grid's four
-- boundary edges to lmrsim/grid/amr-boundary.json. lmr-amr then puts the
-- boundary vertices of refined blocks on those edges instead of on the cubic
-- interpolant of the base grid.
--
-- In 3D the same is done for grids built from a parametric volume: their six faces
-- are made 2^snap_level times finer, as three grids of two layers each (west and
-- east, south and north, bottom and top), in lmrsim/grid/amr-boundary-NNNN-{i,j,k}.
--
-- Grids imported from files or split into grid arrays are not snapped.
amr.snapLevel = tonumber(os.getenv("LMR_AMR_SNAP_LEVEL") or "") -- nil: 4 in 2D, 3 in 3D
amr._sources = setmetatable({}, {__mode = "k"})

if type(StructuredGrid) == "table" and type(StructuredGrid.new) == "function" and not amr._sgWrapped then
   amr._structuredGridNew = StructuredGrid.new
   StructuredGrid.new = function(self, o)
      local g = amr._structuredGridNew(self, o)
      if type(o) == "table" and (o.psurface ~= nil) ~= (o.pvolume ~= nil) then
         amr._sources[g] = o
      end
      return g
   end
   amr._sgWrapped = true
end

-- The faces of the 3D grids built from volumes. Each pair of opposite faces is a grid of its own, of two layers:
-- the same volume and clustering, with one cell across.
local function writeBoundaries3D()
   local level = amr.snapLevel or 3
   local factor = math.tointeger(2 ^ level)
   local dir = lmrconfig.lmrCfg["config-directory"] .. "/grid"
   local gz = (config.grid_format == "gziptext")
   local parts = {}
   for _, rg in ipairs(gridsList) do
      local src = amr._sources[rg.grid]
      if src and src.pvolume then
         local n = {rg.grid:get_niv(), rg.grid:get_njv(), rg.grid:get_nkv()}
         for d, letter in ipairs{"i", "j", "k"} do
            local args = {}
            for k, v in pairs(src) do args[k] = v end
            local m = {}
            for e = 1, 3 do m[e] = (e == d) and 2 or (n[e] - 1) * factor + 1 end
            args.niv, args.njv, args.nkv = m[1], m[2], m[3]
            local fine = amr._structuredGridNew(StructuredGrid, args)
            local name = string.format("%s/amr-boundary-%04d-%s", dir, rg.id, letter)
            if gz then fine:write_to_gzip_file(name .. ".gz") else fine:write_to_raw_binary_file(name) end
         end
         parts[#parts+1] = string.format('{"id": %d, "niv": %d, "njv": %d, "nkv": %d}', rg.id, n[1], n[2], n[3])
      end
   end
   if #parts == 0 then return end
   local f = assert(io.open(dir .. "/amr-boundary.json", "w"))
   f:write(string.format('{"dimensions": 3, "level": %d, "format": "%s", "grids": [\n', level, config.grid_format))
   f:write(table.concat(parts, ",\n"))
   f:write("\n]}\n")
   f:close()
   print(string.format("AMR boundary data (level %d) for %d grids written to %s", level, #parts, dir))
end

function amr.writeBoundaries()
   if type(gridsList) ~= "table" then return end
   os.execute(string.format("rm -f %s/grid/amr-boundary*", lmrconfig.lmrCfg["config-directory"]))
   if config.dimensions == 3 then return writeBoundaries3D() end
   if config.dimensions ~= 2 then return end
   local level = amr.snapLevel or 4
   local factor = math.tointeger(2 ^ level)
   local parts = {}
   for _, rg in ipairs(gridsList) do
      local src = amr._sources[rg.grid]
      if src and src.psurface then
         local niv, njv = rg.grid:get_niv(), rg.grid:get_njv()
         local args = {}
         for k, v in pairs(src) do args[k] = v end
         args.niv = (niv - 1) * factor + 1
         args.njv = (njv - 1) * factor + 1
         local fine = amr._structuredGridNew(StructuredGrid, args)
         local function edge(ifix, jfix)
            local pts = {}
            if ifix then
               for j = 0, args.njv - 1 do
                  local v = fine:get_vtx(ifix, j)
                  pts[#pts+1] = string.format("[%.18e, %.18e, %.18e]", v.x, v.y, v.z)
               end
            else
               for i = 0, args.niv - 1 do
                  local v = fine:get_vtx(i, jfix)
                  pts[#pts+1] = string.format("[%.18e, %.18e, %.18e]", v.x, v.y, v.z)
               end
            end
            return "[" .. table.concat(pts, ", ") .. "]"
         end
         parts[#parts+1] = string.format(
            '{"id": %d, "niv": %d, "njv": %d, "west": %s, "east": %s, "south": %s, "north": %s}',
            rg.id, niv, njv, edge(0, nil), edge(args.niv - 1, nil), edge(nil, 0), edge(nil, args.njv - 1))
      end
   end
   if #parts == 0 then return end
   local fileName = lmrconfig.lmrCfg["config-directory"] .. "/grid/amr-boundary.json"
   local f = assert(io.open(fileName, "w"))
   f:write(string.format('{"level": %d, "grids": [\n', level))
   f:write(table.concat(parts, ",\n"))
   f:write("\n]}\n")
   f:close()
   print(string.format("AMR boundary data (level %d) for %d grids written to %s", level, #parts, fileName))
end

if type(writeGridFiles) == "function" and not amr._wgWrapped then
   local writeGridFilesWithoutAMR = writeGridFiles
   writeGridFiles = function(...)
      writeGridFilesWithoutAMR(...)
      amr.writeBoundaries()
   end
   amr._wgWrapped = true
end

-- The initial state at the refined levels (config.amr.exact_start, EILMER_PATCH_AMR.md section 23).
--
-- At step 0 the runtime refines the base mesh around the initial state's jumps. Taken from the base cells, a
-- slanted shock would start as a staircase of base cells, and the ripples from that stay in the flow.
-- So prep evaluates each initial state that is a function of (x, y, z) where it jumps, at every level:
-- starting from the base leaves, a leaf in which the state changes by more than amr.startTolerance within
-- a cell (between its vertices and centre) has the states of its children written, by the core's own
-- writer, to lmrsim/amr/start/root-NNNN/; its children are looked at in turn. Elsewhere the state is smooth on
-- the cells there, and the runtime transfers it from them. startstate.d reads the files.
amr.startTolerance = 0.01

-- Lagrange weights of gridinterp.d: nodes s .. s+#w-1 of nv nodes, at fractional position f.
local function lagrangeWeights(f, nv, order)
   local m = math.min(order + 1, nv)
   if m <= 1 then return 0, {1.0} end
   local s = math.floor(f) - (m // 2 - 1)
   s = math.max(0, math.min(s, nv - m))
   local w = {}
   for a = 0, m - 1 do
      local wa = 1.0
      for b = 0, m - 1 do
         if b ~= a then wa = wa * (f - (s + b)) / (a - b) end
      end
      w[a + 1] = wa
   end
   return s, w
end

-- A function of fractional base indices (fi, fj, fk) giving the place on grid, as evalIndexSpace (gridinterp.d).
-- Curved walls are not snapped here: the cells there are then off by far less than their size.
local function placeOnGrid(grid, order)
   local nv = {grid:get_niv(), grid:get_njv(), (config.dimensions == 3) and grid:get_nkv() or 1}
   local vertices = {}
   local function vertex(i, j, k)
      local n = i + nv[1] * (j + nv[2] * k)
      local v = vertices[n]
      if not v then
         local p = (nv[3] > 1) and grid:get_vtx(i, j, k) or grid:get_vtx(i, j)
         v = {p.x, p.y, p.z}
         vertices[n] = v
      end
      return v
   end
   return function(fi, fj, fk)
      local si, wi = lagrangeWeights(fi, nv[1], order)
      local sj, wj = lagrangeWeights(fj, nv[2], order)
      local sk, wk = lagrangeWeights(fk, nv[3], order)
      local x, y, z = 0.0, 0.0, 0.0
      for c = 1, #wk do
         for b = 1, #wj do
            local wbc = wj[b] * wk[c]
            if wbc ~= 0.0 then
               for a = 1, #wi do
                  local w = wi[a] * wbc
                  if w ~= 0.0 then
                     local v = vertex(si + a - 1, sj + b - 1, sk + c - 1)
                     x = x + w * v[1]; y = y + w * v[2]; z = z + w * v[3]
                  end
               end
            end
         end
      end
      return x, y, z
   end
end

-- How much two states (tables with FlowState's fields) differ: the largest relative change of p, T, T_modes and the
-- turbulence and magnetic quantities, change of velocity over speed plus sound speed, change of a mass fraction.
function amr.stateJump(s, t)
   local function relative(a, b)
      if not a or not b or a == b then return 0.0 end
      local least = math.min(math.abs(a), math.abs(b))
      return (least > 0.0) and math.abs(a - b) / least or math.huge
   end
   local jump = math.max(relative(s.p, t.p), relative(s.T, t.T))
   for _, k in ipairs{"tke", "omega", "nuhat", "Bx", "By", "Bz"} do jump = math.max(jump, relative(s[k], t[k])) end
   for _, k in ipairs{"T_modes", "turb"} do
      if type(s[k]) == "table" and type(t[k]) == "table" then
         for i, v in pairs(s[k]) do jump = math.max(jump, relative(v, t[k][i])) end
      end
   end
   if type(s.massf) == "table" and type(t.massf) == "table" then
      for name, v in pairs(s.massf) do jump = math.max(jump, math.abs(v - (t.massf[name] or 0.0))) end
      for name, v in pairs(t.massf) do jump = math.max(jump, math.abs(v - (s.massf[name] or 0.0))) end
   end
   local function norm(x, y, z) return math.sqrt(x^2 + y^2 + z^2) end
   local u, v, w = s.velx or 0.0, s.vely or 0.0, s.velz or 0.0
   local u2, v2, w2 = t.velx or 0.0, t.vely or 0.0, t.velz or 0.0
   local dV = norm(u - u2, v - v2, w - w2)
   if dV > 0.0 then
      local scale = 0.5 * (norm(u, v, w) + norm(u2, v2, w2) + (s.a or 0.0) + (t.a or 0.0))
      jump = math.max(jump, dV / scale)
   end
   return jump
end

-- Write the refined initial states of base block id. Returns the number of leaves written.
function amr.writeStartOfBlock(s, id, budget)
   local blk = fluidBlocks[id + 1]
   local dir = string.format("%s/amr/start/root-%04d", lmrconfig.lmrCfg["config-directory"], id)
   os.execute("rm -rf " .. dir)
   local fill = blk.initialState
   if not s.exact_start or type(fill) ~= "function" then return 0 end
   local dims = config.dimensions
   local three = (dims == 3)
   local bs = {}
   for d = 1, 3 do bs[d] = (d <= dims) and math.tointeger(s.block_size[d] or s.block_size[#s.block_size]) or 1 end
   local nLeaves = {blk.nic // bs[1], blk.njc // bs[2], three and blk.nkc // bs[3] or 1}
   local place = placeOnGrid(blk.grid, s.grid_order)
   local function state(x, y, z)
      local st = fill(x, y, z)
      return (type(st) == "table") and st or _FlowState.toTable(st) -- the core's own flow states are handles
   end

   -- Does the state jump within a cell of leaf (i, j, k) of this level?
   local function jumps(level, leaf)
      local h = 1.0 / 2^level
      local nvi, nvj = bs[1] + 1, bs[2] + 1
      local at = {}
      local function vertex(i, j, k)
         local n = i + nvi * (j + nvj * k)
         local v = at[n]
         if not v then
            local x, y, z = place((leaf[1] * bs[1] + i) * h, (leaf[2] * bs[2] + j) * h,
                                  three and (leaf[3] * bs[3] + k) * h or 0)
            v = {x, y, z, state(x, y, z)}
            at[n] = v
         end
         return v
      end
      for k = 0, bs[3] - 1 do
         for j = 0, bs[2] - 1 do
            for i = 0, bs[1] - 1 do
               local corners = {}
               local x, y, z = 0.0, 0.0, 0.0
               for dk = 0, three and 1 or 0 do
                  for dj = 0, 1 do
                     for di = 0, 1 do
                        local v = vertex(i + di, j + dj, k + dk)
                        corners[#corners+1] = v
                        x = x + v[1]; y = y + v[2]; z = z + v[3]
                     end
                  end
               end
               local n = #corners
               local centre = state(x / n, y / n, z / n)
               for _, v in ipairs(corners) do
                  if amr.stateJump(centre, v[4]) > amr.startTolerance then return true end
               end
            end
         end
      end
      return false
   end

   local boxes = {}
   -- The children of a leaf: a box of twice block_size cells at the next level, as one file.
   local function writeChildren(level, leaf)
      if #boxes == 0 then os.execute("mkdir -p " .. dir) end
      local h = 1.0 / 2^(level + 1)
      local n = {2 * bs[1], 2 * bs[2], three and 2 * bs[3] or 1}
      local function at(r, d) return (2 * leaf[d] * bs[d] + math.floor(r * n[d] + 0.5)) * h end
      local args = {niv = n[1] + 1, njv = n[2] + 1}
      _amrStartPlace = function(r, t, q)
         local x, y, z = place(at(r, 1), at(t, 2), three and at(q, 3) or 0)
         return {x = x, y = y, z = z}
      end
      if three then
         args.nkv = n[3] + 1
         args.pvolume = LuaFnVolume:new{luaFnName = "_amrStartPlace"}
      else
         args.psurface = LuaFnSurface:new{luaFnName = "_amrStartPlace"}
      end
      local g = (amr._structuredGridNew or StructuredGrid.new)(StructuredGrid, args)
      -- The core names the file after a block: borrow an id that no block has, then move it.
      local borrowed = #fluidBlocks + #(solidBlocks or {}) + 1000000 + id
      writeInitialFluidFile(borrowed, g, fill, gridsList[id + 1].omegaz)
      local ext = (config.field_format == "gziptext") and lmrconfig.lmrCfg["gzip-extension"] or ""
      local from = lmrconfig.fluidFilename(lmrconfig.lmrCfg["initial-field-directory"], borrowed) .. ext
      assert(os.rename(from, string.format("%s/box-%06d%s", dir, #boxes, ext)))
      boxes[#boxes+1] = string.format("[%d, %d, %d, %d]", level, leaf[1], leaf[2], leaf[3])
   end

   local family = three and 8 or 4
   local queue, tail = {}, 0 -- a counter of its own: #queue means nothing once its first entries are cleared
   local function push(level, leaf) tail = tail + 1; queue[tail] = {level, leaf} end
   for k = 0, nLeaves[3] - 1 do
      for j = 0, nLeaves[2] - 1 do
         for i = 0, nLeaves[1] - 1 do push(0, {i, j, k}) end
      end
   end
   local head, full = 1, false
   while head <= tail do
      local level, leaf = queue[head][1], queue[head][2]
      queue[head] = nil
      head = head + 1
      if level < s.max_level and jumps(level, leaf) then
         if (#boxes + 1) * family > budget then full = true; break end
         writeChildren(level, leaf)
         for dk = 0, three and 1 or 0 do
            for dj = 0, 1 do
               for di = 0, 1 do
                  push(level + 1, {2 * leaf[1] + di, 2 * leaf[2] + dj, three and 2 * leaf[3] + dk or 0})
               end
            end
         end
      end
   end
   _amrStartPlace = nil
   if full then
      print(string.format("AMR WARNING: the initial state of block %d varies over more leaves than max_blocks = %d; " ..
                          "beyond them the first mesh takes it from the base cells.", id, s.max_blocks))
   end
   if #boxes > 0 then
      local f = assert(io.open(dir .. "/boxes.json", "w"))
      f:write(string.format('{"block_size": [%d, %d, %d], "boxes": [\n', bs[1], bs[2], bs[3]))
      f:write(table.concat(boxes, ",\n"))
      f:write("\n]}\n")
      f:close()
   end
   return #boxes * family
end

function amr.writeStart()
   local s = amr.settings()
   if not s.enabled or config.solver_mode == "steady" or s.regrid_interval <= 0 then return end
   local total = 0
   for _, id in ipairs(fluidBlockIdsForPrep) do
      total = total + amr.writeStartOfBlock(s, id, s.max_blocks - total)
   end
   if total > 0 then print(string.format("AMR: initial state evaluated on %d refined leaves", total)) end
end

if type(buildGridAndFieldFiles) == "function" and not amr._bgWrapped then
   local buildGridAndFieldFilesWithoutAMR = buildGridAndFieldFiles
   buildGridAndFieldFiles = function(...)
      buildGridAndFieldFilesWithoutAMR(...)
      amr.writeStart()
   end
   amr._bgWrapped = true
end

-- H2 stand-in: run amr.prep() after prep writes the runtime config.
if type(buildRuntimeConfigFiles) == "function" and not amr._wrapped then
   local buildRuntimeConfigFilesWithoutAMR = buildRuntimeConfigFiles
   buildRuntimeConfigFiles = function(...)
      buildRuntimeConfigFilesWithoutAMR(...)
      amr.prep()
   end
   amr._wrapped = true
end

return amr
