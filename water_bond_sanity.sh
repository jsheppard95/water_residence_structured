#!/usr/bin/env bash
set -euo pipefail

BASE="/home/jsheppard/research/aslov2/ff99sbildn_tip4pew/sim-3kbar_106.170ns/Analysis_200-500ns"
TPR="$BASE"/"npt.tpr"
XTC="$BASE"/"npt_ri.xtc"
N=20          # how many water molecules to test
DT="-dt 10"         # e.g. set to "-dt 10" to sample every 10 ps (optional)
OUT_TIME=300000  # output time in ps

# 1) ensure we have a frame to sample resids from
if [[ ! -f frame.gro ]]; then
  gmx_mpi trjconv -s "$TPR" -f "$XTC" -o "$BASE"/frame.gro -dump "$OUT_TIME"
fi

# 2) extract SOL/TIP4P oxygen resids from the .gro (assumes atom name "OW")
# GRO fixed columns: resid(1-5), resname(6-10), atomname(11-15)
mapfile -t RESIDS < <(
  awk '
    NR>2 {
      resid = substr($0,1,5); gsub(/ /,"",resid);
      resn  = substr($0,6,5); gsub(/ /,"",resn);
      atom  = substr($0,11,5); gsub(/ /,"",atom);
      if ((resn=="SOL" || resn=="TIP4" || resn=="WAT") && atom=="OW") print resid;
    }
  ' "$BASE"/frame.gro | sort -n | uniq | shuf -n "$N"
)

if [[ ${#RESIDS[@]} -eq 0 ]]; then
  echo "No water oxygens found. Check resname/atomname in frame.gro (OW/SOL/TIP4?)." >&2
  exit 1
fi

echo "Testing ${#RESIDS[@]} water residues: ${RESIDS[*]}"

# 3) build a single multi-selection string: OW-HW1 and OW-HW2 per resid
SEL=""
for r in "${RESIDS[@]}"; do
  # Add both bonds for this residue as separate selections
  SEL+="resid ${r} and name OW plus resid ${r} and name HW1;"
  SEL+="resid ${r} and name OW plus resid ${r} and name HW2;"
done
SEL="${SEL%;}"   # trim trailing ;

# 4) run once over the full trajectory
gmx_mpi distance -s "$TPR" -f "$XTC" ${DT} \
  -select "$SEL" \
  -oall "$BASE"/dist_water_sample.xvg

echo "Wrote dist_water_sample.xvg"
echo "Tip: look for any spikes to ~box-size; bonds should sit ~0.096 nm."