#!/bin/bash
# 2026-12-02: PMT-mode runs added after the II chain: config 3 redefined as Ar + CaF2 window (PMT), config 4 Xe + CaF2 window (PMT).
# Same fields (cathode 16 kV, gate 7 kV, anode 0 V -> EL 1000 kV/m; drift_v default 1 mm/us), 600 decays each (24 x 25).
W=~/kingcrab-fixgeom-work; cd $W; LOG=$W/fields16k7k_chain.status; D=20261202
until grep -q "chain finished" $LOG; do sleep 60; done
source ~/geant4-11.2.2/install/bin/geant4.sh; NX=~/nexus-install/bin/nexus
say() { echo "$(date '+%F %T')  $*" >> $LOG; }
EL='s|^/Geometry/KingCRAB/EL_field_intensity .*|/Geometry/KingCRAB/EL_field_intensity 1000 kV/m\n/run/printProgress 1|'
run() { local L=$1 BASE=macros/$2 J=$3 P=$4 S=$5 OUT=$6 start=$(date +%s); mkdir -p $OUT; say "$L start: $J x $P -> $OUT"
  for k in $(seq 1 $J); do N=$(basename $2)_part$k; C=macros/F_${L}_$k
    sed -e "s|^/nexus/random_seed .*|/nexus/random_seed            $((S+k))|" \
        -e "s|^/nexus/persistency/output_file .*|/nexus/persistency/output_file $OUT/$N|" -e "$EL" $BASE.config.mac > $C.config.mac
    grep -q "EL_field_intensity 1000 kV/m" $C.config.mac && grep -q "window true" $C.config.mac || { say "ERROR: settings missing in $C"; exit 1; }
    sed "s|$BASE.config.mac|$C.config.mac|" $BASE.init.mac > $C.init.mac
    /usr/bin/time -f "wall %e s maxrss %M kB" $NX -b -n $P $C.init.mac > $OUT/$N.log 2>&1 &
  done; wait
  say "$L done in $(( $(date +%s)-start )) s; ok $(grep -L -E 'FatalException|Segmentation' $OUT/*.log | wc -l)/$J; run end $(grep -l 'Run 0 end' $OUT/*.log | wc -l)/$J"
  python3 ana_s1s2_timing.py $OUT $OUT/summary.json > $OUT/ana.log 2>&1; say "$L analysis exit $?"; }
run C3P KingCRAB_NeedlePMT_Ar_window 24 25 2026121100 f16k7k-config3-PMT-Ar-window-$D-600
run C4P KingCRAB_NeedlePMT_Xe_window 24 25 2026121200 f16k7k-config4-PMT-Xe-window-$D-600
say "PMT chain finished"
