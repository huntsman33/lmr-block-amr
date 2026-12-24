#!/bin/bash
# run.sh: the Richardson sensor's estimate inside a run against the same estimate made from separate runs.
#
#   ./run.sh        in $STUDY (default ./study), about a minute
#
# On the flat plate (viscous, stretched cells), tau = R24(I U48) - I R48(U48), where U48 is the state of a short
# run on the uniform 48 mesh, I averages it onto the 24 mesh and R is the change over one step of 1e-12 s:
#   - outside the runtime: one such step on each uniform mesh;
#   - inside: the sensor's own values on the 48 mesh (LMR_AMR_RICHARDSON_DUMP=1), from its shadow blocks.
# The two must agree. The run also adapts for a few regrids, so that the shadow follows a changing mesh.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
mkdir -p "$STUDY"
python3 "$HERE/check.py" "$HERE/../../examples" "$STUDY"
