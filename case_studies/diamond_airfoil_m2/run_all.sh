#!/bin/sh
# Run all six cases one at a time (6 physical cores each), medium meshes first,
# then rebuild the comparison plots and checks in diamond_airfoil_m2/results.
cd "${0%/*}" || exit 1
./setup_cases.sh
for c in diamond_airfoil_m2 diamond_airfoil_m2_a5 diamond_airfoil_m2_a0_coarse diamond_airfoil_m2_a5_coarse diamond_airfoil_m2_a0_fine diamond_airfoil_m2_a5_fine; do
    echo "start $c $(date +%T)"
    ../$c/Allrun && echo "done  $c $(date +%T)" || echo "FAILED $c $(date +%T)"
    if [ -f compare.py ]; then python3 compare.py > log.compare 2>&1 || echo "compare failed"; fi
done
