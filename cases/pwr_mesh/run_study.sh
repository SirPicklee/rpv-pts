#!/bin/bash
# Mesh-independence study (week 5): the 1 % loop-flow plume (LOOP=45) on
# three meshes that differ only in the background cell size.
#     bash run_study.sh coarse medium     # first night  (~5 h)
#     ITER=4000 bash run_study.sh fine    # second night (~10 h)
# Works in ~/run (Linux disk); copies logs, postProcessing and wall maps back
# to the repo: cases/pwr_mesh/<level>/ and results/pwr_mesh/<level>/.
set -eo pipefail
R=${R:-/mnt/c/Users/tufan/Desktop/kaza/rpv-pts}
RUN=${RUN:-$HOME/run}
ITER=${ITER:-5000}
AVG=${AVG:-3000:4000}     # iterations to average the wall map over

for L in "$@"; do
    case $L in
        coarse) BG=0.13333 ;;
        medium) BG=0.1 ;;
        fine)   BG=0.075 ;;
        *) echo "unknown level $L (coarse|medium|fine)" >&2; exit 1 ;;
    esac
    echo "===== $L: background $BG m, $(date)"
    M=$RUN/mesh_$L
    P=$RUN/plume_$L
    # exclude time directories (0, 0.5, 1, ...) but keep 0.orig
    rsync -a --delete --exclude 'processor*' --exclude '/0/' --exclude '/0.[0-9]*/' --exclude '/[1-9]*/' \
          --exclude 'constant/polyMesh' --exclude 'postProcessing' --exclude 'log.*' \
          $R/cases/pwr_mixing/ $M/
    (cd $M && STEP=$R/cad/pwr/fluid.stp BG=$BG bash Allmesh)
    rsync -a --delete --exclude 'processor*' --exclude '/0/' --exclude 'postProcessing' --exclude 'log.*' \
          $R/cases/pwr_plume/ $P/
    (cd $P && MESH_CASE=$M LOOP=45 bash Allrun $ITER)

    mkdir -p $R/cases/pwr_mesh/$L
    cp $M/log.checkMesh $M/log.background $R/cases/pwr_mesh/$L/
    rsync -a $P/log.* $P/postProcessing $R/cases/pwr_mesh/$L/
    pvbatch $R/cases/pwr_plume/post/wall_htc.py $P $ITER $R/results/pwr_mesh/$L | tee $R/cases/pwr_mesh/$L/wall_htc.txt
    # time-averaged wall map over AVG (the plume fluctuates; one snapshot is not enough)
    (cd $P && reconstructPar -time $AVG > log.reconstructAvg 2>&1)
    pvbatch $R/cases/pwr_plume/post/wall_htc.py $P $AVG $R/results/pwr_mesh/$L | tee $R/cases/pwr_mesh/$L/wall_htc_avg.txt
    echo "===== $L done, $(date)"
done
