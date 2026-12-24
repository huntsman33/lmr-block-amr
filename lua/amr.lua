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
   transfer = "linear",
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
-- interpolant of the base grid. 2D only; grids imported from files, built
-- from volumes, or split into grid arrays are not snapped.
amr.snapLevel = tonumber(os.getenv("LMR_AMR_SNAP_LEVEL") or "4")
amr._sources = setmetatable({}, {__mode = "k"})

if type(StructuredGrid) == "table" and type(StructuredGrid.new) == "function" and not amr._sgWrapped then
   amr._structuredGridNew = StructuredGrid.new
   StructuredGrid.new = function(self, o)
      local g = amr._structuredGridNew(self, o)
      if type(o) == "table" and o.psurface ~= nil and o.pvolume == nil then
         amr._sources[g] = o
      end
      return g
   end
   amr._sgWrapped = true
end

function amr.writeBoundaries()
   if config.dimensions ~= 2 or type(gridsList) ~= "table" then return end
   local factor = math.tointeger(2 ^ amr.snapLevel)
   local parts = {}
   for _, rg in ipairs(gridsList) do
      local src = amr._sources[rg.grid]
      if src then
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
   f:write(string.format('{"level": %d, "grids": [\n', amr.snapLevel))
   f:write(table.concat(parts, ",\n"))
   f:write("\n]}\n")
   f:close()
   print(string.format("AMR boundary data (level %d) for %d grids written to %s", amr.snapLevel, #parts, fileName))
end

if type(writeGridFiles) == "function" and not amr._wgWrapped then
   local writeGridFilesWithoutAMR = writeGridFiles
   writeGridFiles = function(...)
      writeGridFilesWithoutAMR(...)
      amr.writeBoundaries()
   end
   amr._wgWrapped = true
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
