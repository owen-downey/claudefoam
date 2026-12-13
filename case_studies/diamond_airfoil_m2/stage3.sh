#!/bin/sh
# One-off: apply Allrun's stage 3 to the already finished stage 2 solutions (not needed after a fresh Allrun).
cd "${0%/*}" || exit 1
. /opt/openfoam13/etc/bashrc
for c in diamond_airfoil_m2 diamond_airfoil_m2_a5 diamond_airfoil_m2_a0_coarse diamond_airfoil_m2_a5_coarse diamond_airfoil_m2_a0_fine diamond_airfoil_m2_a5_fine; do
    echo "start $c $(date +%T)"
    ( cd ../$c && eval "$(sed -n '/^# Stage 3/,$p' Allrun | sed '1i set -e\nrm -rf VTK')" ) && echo "done  $c $(date +%T)" || echo "FAILED $c $(date +%T)"
    python3 compare.py > log.compare 2>&1 || echo "compare failed"
done
