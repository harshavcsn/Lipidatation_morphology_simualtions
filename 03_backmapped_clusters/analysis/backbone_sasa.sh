#!/bin/bash
# ------------------------------------------------------------------
# Per-residue BACKBONE (MainChain) SASA, one file per frame, with frame
# skipping, writing results to a SEPARATE folder from the frame files.
#
#   FRAMEDIR  = where the frame*.gro files already live (read-only here)
#   RESDIR    = where the resarea_*.xvg results are written (plot from here)
#
# Nothing is written into FRAMEDIR: the script cd's into RESDIR and refers
# to the frames by absolute path, so gmx's default area.xvg and any stray
# files land in RESDIR too.
#
# The trajectory has ALREADY been split into frame*.gro, so skipping cannot
# use `gmx trjconv -skip` any more. It is done here at the file-selection
# stage: the frame index is parsed out of the filename and only frames with
#         index % FRAME_SKIP == 0
# are processed. FRAME_SKIP=10 -> frame0, frame10, frame20, ...
#
# NOTE: that index is the number in the .gro filename, i.e. the order
# trjconv wrote them. If you already passed -skip to trjconv, this stacks
# on top of it - multiply by the .xtc dt to get real time spacing.
#
# Physics unchanged:
#     -surface Protein   -> SASA computed with the whole protein present
#     -output  mainchain -> N/CA/C/O contribution extracted from that same
#                           calculation (NOT recomputed on backbone alone)
# With a single frame per gmx call, the "average" area IS that frame's value.
#
# Requires: GROMACS (gmx) on your PATH
# Paper: replicate runs saved every 5 ps, FRAME_SKIP=10 -> one frame per 50 ps.
# ------------------------------------------------------------------
set -uo pipefail
# Deliberately NOT 'set -e': one bad frame should not kill the batch.

# gmx sasa always writes its default -o area.xvg alongside -or. We never
# name it, so every iteration writes the same file and GROMACS would make
# #area.xvg.N# backups until it errors out at 99. Disable backups.
export GMX_MAXBACKUP=-1

# Usage (inside the production folder):
#   bash backbone_sasa.sh                          # paper settings
#   GMX=gmx FRAME_SKIP=1 bash backbone_sasa.sh     # all frames
GMX=${GMX:-gmx}
TPR=${TPR:-prod.tpr}
XTC=${XTC:-prod.xtc}
FRAMEDIR=${FRAMEDIR:-sasa_residue}  # frame*.gro files (made below if missing)
RESDIR=${RESDIR:-sasa_results}      # output: resarea_mainchain_<frame>.xvg
FRAME_SKIP=${FRAME_SKIP:-10}        # process every FRAME_SKIP-th frame (1 = all)
START_IDX=${START_IDX:-0}           # first frame index to consider
END_IDX=${END_IDX:--1}              # last frame index to consider (-1 = no limit)
RESUME=${RESUME:-yes}               # yes = skip frames already present in RESDIR

# --- split the trajectory into one .gro per frame (once) -------------
if [ ! -d "$FRAMEDIR" ]; then
    mkdir -p "$FRAMEDIR"
    echo 0 | $GMX trjconv -s "$TPR" -f "$XTC" -sep -o "$FRAMEDIR/frame.gro" > /dev/null 2>&1
fi

# --- Resolve absolute paths before changing directory ----------------
[ -f "$TPR" ]      || { echo "ERROR: cannot find $TPR" >&2; exit 1; }
[ -d "$FRAMEDIR" ] || { echo "ERROR: cannot find directory $FRAMEDIR" >&2; exit 1; }
TPR_ABS=$(cd "$(dirname "$TPR")" && pwd)/$(basename "$TPR")
FRAMEDIR_ABS=$(cd "$FRAMEDIR" && pwd)
mkdir -p "$RESDIR" || exit 1
RESDIR_ABS=$(cd "$RESDIR" && pwd)

# --- Build the list of frames to actually run ------------------------
selected=()
for f in $(ls "$FRAMEDIR_ABS"/frame*.gro 2>/dev/null | xargs -n1 basename 2>/dev/null | sort -V); do
    idx=$(echo "$f" | sed -E 's/^frame([0-9]+)\.gro$/\1/')
    [ "$idx" = "$f" ] && continue          # filename did not match, skip
    idx=$((10#$idx))                       # strip any leading zeros
    (( idx < START_IDX )) && continue
    (( END_IDX >= 0 && idx > END_IDX )) && continue
    (( idx % FRAME_SKIP != 0 )) && continue
    if [ "$RESUME" = "yes" ] && [ -s "$RESDIR_ABS/resarea_mainchain_${idx}.xvg" ]; then
        continue
    fi
    selected+=("$f")
done

n_present=$(ls "$FRAMEDIR_ABS"/frame*.gro 2>/dev/null | wc -l)
n_frames=${#selected[@]}
if [ "$n_frames" -eq 0 ]; then
    echo "Nothing to do: no frame*.gro in $FRAMEDIR matched the selection,"
    echo "or every selected frame already has a result in $RESDIR."
    echo "(FRAME_SKIP=$FRAME_SKIP, START_IDX=$START_IDX, END_IDX=$END_IDX, RESUME=$RESUME)"
    exit 0
fi

echo ">>> Frames in $FRAMEDIR : $n_present"
echo ">>> Frames to process   : $n_frames (every ${FRAME_SKIP}th)"
echo ">>> Writing results to  : $RESDIR_ABS"
echo ">>> Running gmx sasa (surface=Protein, output=mainchain)..."

cd "$RESDIR_ABS" || exit 1

# Provenance: record what produced the files in this folder
{
    echo "date       : $(date)"
    echo "tpr        : $TPR_ABS"
    echo "frame dir  : $FRAMEDIR_ABS"
    echo "FRAME_SKIP : $FRAME_SKIP"
    echo "START_IDX  : $START_IDX"
    echo "END_IDX    : $END_IDX"
    echo "selection  : -surface Protein -output mainchain -ndots 500"
} >> run_info.txt

i=0
failed=()
errlog="sasa_errors.log"
: > "$errlog"

for f in "${selected[@]}"; do
    idx=$(echo "$f" | sed -E 's/^frame([0-9]+)\.gro$/\1/')
    idx=$((10#$idx))
    echo "===== frame $idx ($f) =====" >> "$errlog"
    if ! $GMX sasa -s "$TPR_ABS" -f "$FRAMEDIR_ABS/$f" \
        -surface Protein -output mainchain -ndots 500 \
        -or "resarea_mainchain_${idx}.xvg" -xvg none \
        >> "$errlog" 2>&1
    then
        echo "" >&2
        echo "  !! frame $idx FAILED - see $RESDIR/$errlog" >&2
        failed+=("$idx")
    fi
    i=$((i + 1))
    printf "\r  %d / %d frames processed" "$i" "$n_frames"
done
echo

cd - > /dev/null

if [ ${#failed[@]} -eq 0 ]; then
    echo ">>> All $n_frames selected frames succeeded."
else
    echo ">>> ${#failed[@]} / $n_frames frame(s) FAILED: ${failed[*]}"
    echo ">>> Check ${RESDIR}/${errlog} for the actual gmx error message(s)."
    echo ">>> Common causes: a molecule broken across PBC, or a blown-up frame."
fi

echo ">>> Output: ${RESDIR}/resarea_mainchain_<frame_index>.xvg"
echo ">>> Plot straight from that folder, e.g.:"
echo "      ls ${RESDIR}/resarea_mainchain_*.xvg | wc -l"
echo ">>> Inspect one file's columns before batch-parsing them all"
echo "    (two selections are active, so expect a Protein block and a mainchain block)."