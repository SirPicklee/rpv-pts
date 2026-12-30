#!/bin/bash
# Speed test: seconds per iteration for a few parallel / solver settings.
# Run in a copy of this case next to the meshed pwr_mixing case:
#     bash bench.sh            (~15-20 min; results in bench.txt)
# Each setting runs 60 iterations; the time per iteration is taken between
# iterations 20 and 60, so start-up (mesh reading, wall distance) is excluded.
set -eo pipefail
cd "$(dirname "$0")"
M=${MESH_CASE:-../pwr_mixing}
grep -q "Mesh OK" $M/log.checkMesh || { echo "mesh in $M missing" >&2; exit 1; }

setup() {
    rm -rf constant 0 processor* postProcessing [1-9]*
    mkdir -p constant
    cp -r $M/constant/polyMesh constant/
    cp $M/constant/{g,pRef,physicalProperties,momentumTransport} constant/
    cp $M/system/decomposeParDict system/
    cp -r $M/0.orig 0
    cp 0.orig/* 0/
    foamDictionary -entry endTime -set 60 system/controlDict > /dev/null
}

run() {   # name  np  "(nx ny nz)"  nNonOrth  extra-mpirun-options
    local name=$1 np=$2 n=$3 nno=$4 opts=$5
    setup
    foamDictionary -entry numberOfSubdomains -set $np system/decomposeParDict > /dev/null
    foamDictionary -entry hierarchical/n -set "$n" system/decomposeParDict > /dev/null
    foamDictionary -entry PIMPLE/nNonOrthogonalCorrectors -set $nno system/fvSolution > /dev/null
    decomposePar > log.bench_decompose 2>&1
    local log="log.bench_$(echo "$name" | tr -c 'A-Za-z0-9\n' '_')"
    mpirun -np $np $opts foamRun -parallel > "$log" 2>&1
    local t20 t60
    t20=$(awk '/^Time = 20s/{f=1} f && /^ExecutionTime/{print $3; exit}' "$log")
    t60=$(grep "^ExecutionTime" "$log" | tail -1 | awk '{print $3}')
    python3 -c "print(f'{\"$name\":28s} {($t60-$t20)/40:6.2f} s/iteration')" | tee -a bench.txt
}

rm -f bench.txt
echo "setting                      time" | tee bench.txt
run "8 cores, nNonOrth 1 (now)"   8 "(4 2 1)" 1 ""
run "4 cores, nNonOrth 1"         4 "(2 2 1)" 1 ""
run "8 cores, nNonOrth 0"         8 "(4 2 1)" 0 ""
run "8 cores bound, nNonOrth 1"   8 "(4 2 1)" 1 "--bind-to core --map-by core"
