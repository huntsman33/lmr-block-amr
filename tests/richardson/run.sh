#!/bin/bash
# run.sh: the Richardson sensor against separate runs, and on MPI ranks against shared memory.
#
#   ./run.sh           both parts, in $STUDY (default ./study), a few minutes
#   ./run.sh check     the estimate against separate runs
#   ./run.sh plate N   the flat plate on N MPI ranks (1, 2 or 4) against shared memory
#   ./run.sh swbli     Hakkinen's interaction on 3 ranks, restarted on 2, and with the sensor only watching
#
# check: on the flat plate (viscous, stretched cells), tau = R24(I U48) - I R48(U48), where U48 is the state of a
# short run on the uniform 48 mesh, I averages it onto the 24 mesh and R is the change over one step of 1e-12 s:
#   - outside the runtime: one such step on each uniform mesh;
#   - inside: the sensor's own values on the 48 mesh (LMR_AMR_RICHARDSON_DUMP=1), from its shadow blocks.
# The two must agree. The run also adapts for a few regrids, so that the shadow follows a changing mesh.
#
# plate, swbli: runs that must choose the same leaves and give every cell bit for bit (ranks.py).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
STUDY=${STUDY:-$PWD/study}
mkdir -p "$STUDY"
EX=$HERE/../../examples
case "${1:-all}" in
    check) python3 "$HERE/check.py" "$EX" "$STUDY" ;;
    plate) python3 "$HERE/ranks.py" "$EX" "$STUDY" plate "$2" ;;
    swbli) python3 "$HERE/ranks.py" "$EX" "$STUDY" swbli ;;
    all) python3 "$HERE/check.py" "$EX" "$STUDY"
         for n in 1 2 4; do python3 "$HERE/ranks.py" "$EX" "$STUDY" plate "$n"; done
         python3 "$HERE/ranks.py" "$EX" "$STUDY" swbli ;;
    *) sed -n '2,7p' "$0"; exit 1 ;;
esac
