
-- Added by tests/history-loads/run.sh.
config.dt_history = 0.02*t_ref
config.dt_loads = 0.1*t_ref
config.write_loads = true
config.boundary_groups_for_loads = "face,top"
setHistoryPoint{x=0.601, y=0.203}
setHistoryPoint{x=0.497, y=0.01}
setHistoryPoint{x=0.3, y=0.5}
setHistoryPoint{x=0.0, y=1.0}
setHistoryPoint{ib=2, i=10, j=10}
