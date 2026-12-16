-- top-bc.lua: the state above the domain: behind or ahead of the undisturbed incident shock at this time.
local s = dofile("shock-states.lua")

local function state(args)
   local xs = 1/6 + (args.y + 2*s.Ms*s.a0*args.t)/math.sqrt(3)
   if args.x < xs then return {p=s.p1, T=s.T1, velx=s.ux, vely=s.uy} end
   return {p=s.p0, T=s.T0, velx=0.0, vely=0.0}
end

function ghostCells(args)
   local g = {}
   for i = 0, 1 do
      local key = "gc" .. i
      g[i] = state{x=args[key .. "x"] or args.x, y=args[key .. "y"] or args.y, t=args.t}
   end
   return g[0], g[1]
end

function interface(args) return state(args) end
