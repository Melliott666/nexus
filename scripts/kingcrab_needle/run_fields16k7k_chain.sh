#!/bin/bash
# 2026-12-02: configs 1-4 rerun on the current geometry (Morgan-matched defaults + needle) with real voltages:
# cathode 16 kV, gate 7 kV, anode/endcap 0 V. EL = 7 kV / 7 mm = 10 kV/cm (1000 kV/m).
# Drift = 9 kV / 828.8 mm (cathode-mesh to gate-mesh faces) = 108.6 V/cm; nexus drift speed is NOT field-derived:
# drift_v stays at the KingCRAB default 1 mm/us (EL_drift_v 2.5 mm/us). 600 Po-210 decays per config (24 jobs x 25).
# Configs 1 and 2 (PMT, argon) differ only in fields on/off, so with fields on they are one run (C12).
W=~/kingcrab-fixgeom-work; cd $W; LOG=$W/fields16k7k_chain.status; D=20261202
source ~/geant4-11.2.2/install/bin/geant4.sh; NX=~/nexus-install/bin/nexus
say() { echo "$(date '+%F %T')  $*" >> $LOG; }
EL='s|^/Geometry/KingCRAB/EL_field_intensity .*|/Geometry/KingCRAB/EL_field_intensity 1000 kV/m\n/run/printProgress 1|'
run() { local L=$1 BASE=macros/$2 J=$3 P=$4 S=$5 OUT=$6 X=${7:-} start=$(date +%s); mkdir -p $OUT; say "$L start: $J x $P -> $OUT"
  for k in $(seq 1 $J); do N=$(basename $2 _part1)_part$k; C=macros/F_${L}_$k
    sed -e "s|^/nexus/random_seed .*|/nexus/random_seed            $((S+k))|" \
        -e "s|^/nexus/persistency/output_file .*|/nexus/persistency/output_file $OUT/$N|" -e "$EL" ${X:+-e "$X"} $BASE.config.mac > $C.config.mac
    grep -q "EL_field_intensity 1000 kV/m" $C.config.mac || { say "ERROR: EL field not set in $C"; exit 1; }
    sed "s|$BASE.config.mac|$C.config.mac|" $BASE.init.mac > $C.init.mac
    /usr/bin/time -f "wall %e s maxrss %M kB" $NX -b -n $P $C.init.mac > $OUT/$N.log 2>&1 &
  done; wait
  say "$L done in $(( $(date +%s)-start )) s; ok $(grep -L -E 'FatalException|Segmentation' $OUT/*.log | wc -l)/$J; run end $(grep -l 'Run 0 end' $OUT/*.log | wc -l)/$J; $(grep -h '\[KingCRAB\] steel' $OUT/*.log | sort | uniq -c | head -1)"; }
O=f16k7k-config12-PMT-Ar-$D-600;   run C12 KingCRAB_NeedlePMT_ArYield 24 25 2026120800 $O
O=f16k7k-config3-II-Ar-$D-600;     run C3  KingCRAB_NeedleII_argon_1bar_Po210_part1 24 25 2026120900 $O
O=f16k7k-config4-II-Xe-window-$D-600; run C4 KingCRAB_NeedleII_xenon_1bar_window_Po210_part1 24 25 2026121000 $O "s|^/Geometry/KingCRAB/window .*|/Geometry/KingCRAB/window true|"
say "chain finished"
