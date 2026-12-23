#!/bin/sh
# Reruns the 14 deterministic searches behind records/ (paper: Table II, rows u >= 3), four at a time.
# Each search writes records/<script>_u<u>_k<k>_s<seed>.json and its progress to outputs/ under the same name.
# The candidate counts reproduce earlier runs that were limited by time. Afterwards run: python3 verify_evidence.py
cd "$(dirname "$0")" || exit 1
mkdir -p outputs
xargs -P 4 -L 1 sh -c 'python3 "$0.py" "$1" "$2" "$3" "$4" > "outputs/$0_u$1_k$2_s$4.txt" 2>&1 && echo "finished $0 u=$1 k=$2"' <<'JOBS'
relsearch 3 2 3198048 1
relsearch 3 3 1241155 1
relsearch 4 2 82479 1
relsearch 4 3 24722 1
relsearch 5 2 24442 7
relsearch 5 3 6099 7
tstar_search 3 2 3625968 11
tstar_search 4 2 114861 11
tstar_search 4 3 74332 11
tstar_search 5 2 7753 11
radius_test 3 2 2108585 5
radius_test 3 3 1392762 5
radius_test 4 2 90166 5
radius_test 4 3 96497 5
JOBS
