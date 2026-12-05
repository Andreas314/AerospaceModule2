#!/bin/bash
# layer_sweep.sh - how many prism layers can we really add?  (meshing only, no solve)
#   ./layer_sweep.sh [-m S|M|L] [-c cores] [nLayers ...]
#   ./layer_sweep.sh -m M -c 6 5 8 10 15
#   (one number per config = nLayers on every part of the body, as in case.inputs)
# Each config runs ./Allrun.pre in its own scratch copy (sweep/<tag>/), so the real
# case is never touched. Results -> layer_sweep.csv + a table at the end.
cd "$(dirname "$0")" || exit 1
mesh=M; cores=
while [ "$#" -gt 0 ]; do case "$1" in
    -m) mesh=$2; shift 2 ;;  -c) cores=$2; shift 2 ;;  -h|--help) sed -n '2,7p' "$0"; exit 0 ;;  *) break ;;
esac; done
configs=("$@"); [ "${#configs[@]}" -eq 0 ] && configs=(5 8 10 15)
src=$PWD; out=$src/layer_sweep.csv
header="tag,mesh,nLayers,cells,attempts,coverage_pct,worst_patch,worst_layers,worst_thk_pct,stack_mm,last_over_cell,checkMesh,hard,soft,volratio_faces,nonorth_max,seconds,verdict"
# a csv from the old body:legs version has other columns -> keep it aside instead of mixing
[ -f "$out" ] && [ "$(head -1 "$out")" != "$header" ] && mv "$out" "$out.old"
[ -f "$out" ] || echo "$header" > "$out"

for cfg in "${configs[@]}"; do
    n=$cfg; [[ "$n" =~ ^[0-9]+$ ]] || { echo "skip '$cfg': give nLayers as an integer"; continue; }
    tag="${mesh}_n${n}${LAYER_SET:+_set$(echo $LAYER_SET | tr " " "-")}"; dir=$src/sweep/$tag
    rm -rf "$dir"; mkdir -p "$dir"
    tar -C "$src" --exclude=./sweep --exclude='./processor*' --exclude=./postProcessing \
        --exclude=./results --exclude='./log.*' --exclude=./0 -cf - . | tar -C "$dir" -xf -
    sed -i -E "s/^nLayers=[0-9]+/nLayers=$n/" "$dir/case.inputs"
    echo ">>> $tag  ($n layers on every body part, mesh $mesh)"
    t0=$(date +%s)
    ( cd "$dir" && ./Allrun.pre -m "$mesh" ${cores:+-c $cores} > sweep.out 2>&1 )
    sec=$(( $(date +%s) - t0 ))
    cd "$dir" || continue
    cells=$(awk '/^ *cells:/ {print $2; exit}' log.checkMesh 2>/dev/null)
    att=$(ls log.snappyHexMesh.try* 2>/dev/null | wc -l)
    cov=$(grep -E 'Added [0-9]+ out of [0-9]+ cells' log.snappyHexMesh 2>/dev/null | tail -1 | sed -E 's/.*\(([0-9.eE+-]+)%\).*/\1/')
    # WORST patch of the last ACHIEVED layer table ("layers overall thickness"): name, avg layers, thickness [%]
    # (snappy also prints a table of the REQUESTED layers earlier in the log - only the last table counts).
    # No part names: every patch in the table is checked, so this works for any STL.
    worst=$(awk '/layers +overall +thickness/ {inTab=1; w=""; wl=1e9; next}
                 inTab && NF>=5 && $2 ~ /^[0-9]+$/ && $3 ~ /^[0-9.]+$/ { if ($3+0 < wl) {wl=$3+0; w=$1","$3","$5} next }
                 inTab && NF==0 && w!="" {inTab=0}
                 END {print (w=="" ? ",," : w)}' log.snappyHexMesh 2>/dev/null)
    info=$(grep -E '^  all +n=' sweep.out | head -1)
    stack=$(sed -nE 's/.*total=([0-9.e+-]+).*/\1/p' <<< "$info" | awk '{printf "%.3f", $1*1000}')
    ratio=$(sed -nE 's/.*= ([0-9.]+) x surface cell.*/\1/p' <<< "$info")
    # checkMesh: "soft" = stiffness warnings that every y+~1 prism-layer mesh triggers
    # (small determinant, face tets, concave, interpolation weight, volume ratio);
    # "hard" = any other *** line (skewness, openness, negative volume, non-orthogonality...)
    soft_re='face tets|determinant|concave|interpolation weight|volume ratio|flatness|warpage'
    hard=$(grep -E '^ *\*\*\*' log.checkMesh 2>/dev/null | grep -Eiv "$soft_re" | wc -l)
    soft=$(grep -E '^ *\*\*\*' log.checkMesh 2>/dev/null | grep -Eic "$soft_re")
    vr=$(grep 'small volume ratio' log.checkMesh 2>/dev/null | sed -E 's/.*faces: *([0-9]+).*/\1/'); vr=${vr:-0}
    no=$(sed -nE 's/.*non-orthogonality Max: *([0-9.]+).*/\1/p' log.checkMesh 2>/dev/null | head -1)
    chk=$([ -s log.checkMesh ] && [ "$hard" -eq 0 ] && echo OK || echo FAIL)
    # verdict: coverage >= 90 %, the WORST patch still has >= 5 layers on average (project requirement),
    #          no HARD checkMesh failure
    wl=$(cut -d, -f2 <<< "$worst")
    v=$(awk -v c="${cov:-0}" -v wl="${wl:-0}" -v k="$chk" \
        'BEGIN{print (c>=90 && wl>=5 && k=="OK") ? "PASS" : "FAIL"}')
    echo "$tag,$mesh,$n,${cells:-},$att,${cov:-},$worst,$stack,$ratio,$chk,$hard,$soft,$vr,${no:-},$sec,$v" >> "$out"
    rm -rf processor* 0 constant/polyMesh    # keep only logs (small)
    cd "$src" || exit 1
done

echo; echo "layer_sweep.csv:"
column -s, -t "$out" 2>/dev/null || cat "$out"
echo; echo "Pick the largest PASS row; set nLayers in case.inputs. Logs: sweep/<tag>/"
