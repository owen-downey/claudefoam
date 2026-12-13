#!/bin/sh
# Create the six cases (3 meshes x 2 angles of attack) from this directory.
cd "${0%/*}" || exit 1
NP=6
make() {  # name factor alpha stage2_end stage3_end
    d=../$1
    mkdir -p $d/0 $d/constant $d/system $d/results
    [ "$d" = "../diamond_airfoil_m2" ] || cp gen.py theory.py postprocess.py $d/
    sed "s/@S@/$2/g; s/@A@/$3/g; s/@N@/$4/g; s/@N3@/$5/g; s/@NP@/$NP/g" run_template > $d/Allrun
    chmod +x $d/Allrun
    touch $d/$1.foam
}
make diamond_airfoil_m2            1.0  0 30000 52000
make diamond_airfoil_m2_a0_coarse  0.7  0 22000 44000
make diamond_airfoil_m2_a0_fine    1.4  0 32000 50000
make diamond_airfoil_m2_a5         1.0  5 30000 52000
make diamond_airfoil_m2_a5_coarse  0.7  5 22000 44000
make diamond_airfoil_m2_a5_fine    1.4  5 32000 50000
