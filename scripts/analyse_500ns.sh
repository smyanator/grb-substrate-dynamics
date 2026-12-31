#!/usr/bin/env bash
# GrB apo and holo: per-run analysis over the matched 50 to 490 ns window.
#     bash analyse_500ns.sh
# Every GROMACS call logs to analysis_500ns/logs/ so nothing fails silently.
set -uo pipefail          # NOT -e: we check each command ourselves and report it

WORK="$(pwd)/analysis_500ns"
LOGS="$WORK/logs"
PROTEASE_LAST=3580        # protease is atoms 1..3580 in BOTH holo and apo

die() { echo; echo "FAILED: $*"; echo "Check the log above. Nothing was corrupted."; exit 1; }

# run a gmx command, log it, stop loudly if it fails
G() {
  local tag="$1"; shift
  local log="$LOGS/${tag}.log"
  if ! "$@" >"$log" 2>&1 </dev/null; then
    echo "  gmx step '$tag' failed. Last 25 lines of $log:"
    tail -25 "$log" | sed 's/^/    /'
    die "$tag"
  fi
}
# same, but feeds group numbers to gmx on stdin
GI() {
  local tag="$1" input="$2"; shift 2
  local log="$LOGS/${tag}.log"
  if ! echo "$input" | "$@" >"$log" 2>&1; then
    echo "  gmx step '$tag' failed. Last 25 lines of $log:"
    tail -25 "$log" | sed 's/^/    /'
    die "$tag"
  fi
}

echo "=== 0. checks ==="
command -v gmx    >/dev/null || die "gmx not found. brew install gromacs"
echo "gmx:    $(gmx --version 2>/dev/null | awk -F: '/GROMACS version/{print $2}' | xargs)"
echo "free:   $(df -g . | tail -1 | awk '{print $4}') GB"

mkdir -p "$WORK" "$LOGS"; cd "$WORK"

echo
echo "=== 1. trajectories ==="
# Production trajectories are not distributed with this repository. Place each
# run under analysis_500ns/runs/<run>/ holding prod.xtc and sol.tpr, then rerun.
[ -d runs ] || die "no runs/ directory under $WORK (see README.md)"
RUNLIST="$WORK/.runlist"
find runs -name prod.xtc | sed 's|/prod.xtc||' | sort > "$RUNLIST"
sed 's/^/  /' "$RUNLIST"

echo
echo "=== 3. analyse all replicates ==="
OUT="$WORK/grb_rmsd_all_500ns.csv"
echo "time_ns,series,rmsd_A" > "$OUT"
DID=0

while IFS= read -r RUNDIR <&3; do
  NAME=$(basename "$RUNDIR")
  REP="${NAME##*_}"
  echo
  echo "--- $NAME"
  pushd "$RUNDIR" >/dev/null || die "cd $RUNDIR"

  # Atom count straight from the XTC header: magic(1995) then natoms, both
  # big-endian int32. Instant, and it never touches the 500 ns of frames.
  SOLUTE_N=$(python3 -c "
import struct,sys
m,n=struct.unpack('>ii',open('prod.xtc','rb').read(8))
sys.exit('bad xtc magic %d'%m) if m!=1995 else print(n)")
  [ -n "${SOLUTE_N:-}" ] || die "could not read atom count from prod.xtc"
  echo "  solute atoms in trajectory: $SOLUTE_N"
  echo "  frames so far: $(ls -lh prod.xtc | awk '{print $5}')"

  # 3a. index group for the solute, built against the FULL (solvated) tpr
  G "${NAME}_select_full" gmx select -s prod.tpr -on full.ndx \
      -select "\"Solute\" atomnr 1 to $SOLUTE_N"

  # 3b. tpr trimmed to those atoms so it matches prod.xtc
  GI "${NAME}_convert_tpr" "0" gmx convert-tpr -s prod.tpr -n full.ndx -o sol.tpr

  # 3c. reassemble molecules split across the box edge.
  #     Skip this and apo reads ~26 A of motion that never happened.
  GI "${NAME}_pbc_whole" "0" gmx trjconv -s sol.tpr -f prod.xtc -pbc whole -o whole.xtc

  # 3d. analysis groups, against the trimmed tpr. Order fixes the numbering:
  #     0 = Protease_BB, 1 = Protease_CA, 2 = Peptide (holo only)
  if [ "$SOLUTE_N" -gt "$PROTEASE_LAST" ]; then
    SEL="\"Protease_BB\" atomnr 1 to $PROTEASE_LAST and name N CA C O;
         \"Protease_CA\" atomnr 1 to $PROTEASE_LAST and name CA;
         \"Peptide\" atomnr $((PROTEASE_LAST+1)) to $SOLUTE_N"
    HAS_PEP=1
  else
    SEL="\"Protease_BB\" atomnr 1 to $PROTEASE_LAST and name N CA C O;
         \"Protease_CA\" atomnr 1 to $PROTEASE_LAST and name CA"
    HAS_PEP=0
  fi
  G "${NAME}_select_groups" gmx select -s sol.tpr -on sel.ndx -select "$SEL"
  echo "  groups: $(grep -c '^\[' sel.ndx) built"

  # 3e. protease Ca RMSD: fit on backbone, measure Ca
  GI "${NAME}_rms_ca" "0 1" gmx rms -s sol.tpr -f whole.xtc -n sel.ndx \
      -o rmsd_ca.xvg -tu ns
  case "$NAME" in holo*) LBL="holo protease Ca $REP" ;; *) LBL="apo protease Ca $REP" ;; esac
  grep -v '^[#@]' rmsd_ca.xvg | awk -v l="$LBL" '{printf "%.2f,%s,%.2f\n",$1,l,$2*10}' >> "$OUT"
  echo "  $LBL: $(grep -vc '^[#@]' rmsd_ca.xvg) points, ends at $(grep -v '^[#@]' rmsd_ca.xvg | tail -1 | awk '{printf "%.1f ns", $1}')"

  # 3f. peptide needs nojump, not whole: a ligand can drift a whole box length
  #     without ever being split, which -pbc whole cannot repair.
  if [ "$HAS_PEP" -eq 1 ]; then
    GI "${NAME}_pbc_nojump" "0" gmx trjconv -s sol.tpr -f whole.xtc -pbc nojump -o nj.xtc
    GI "${NAME}_rms_pep" "0 2" gmx rms -s sol.tpr -f nj.xtc -n sel.ndx \
        -o rmsd_pep.xvg -tu ns
    grep -v '^[#@]' rmsd_pep.xvg | awk -v l="holo substrate peptide $REP" '{printf "%.2f,%s,%.2f\n",$1,l,$2*10}' >> "$OUT"
    echo "  peptide: $(grep -vc '^[#@]' rmsd_pep.xvg) points"
  fi

  # 3g. per-residue RMSF over the production window, for the next figure
  GI "${NAME}_rmsf" "1" gmx rmsf -s sol.tpr -f whole.xtc -n sel.ndx \
      -o rmsf_ca.xvg -res -b 50000 -e 490000
  echo "  rmsf written"

  DID=$((DID+1))
  popd >/dev/null
done 3< "$RUNLIST"

[ "$DID" -gt 0 ] || die "no replicate-1 runs were processed"

echo
echo "=== done ==="
echo "CSV:  $OUT"
echo "RMSF: $WORK/runs/runs/*_r[123]/rmsf_ca.xvg"
echo
awk -F, 'NR>1 && $1>=50 && $1<=490 { s[$2]+=$3; ss[$2]+=$3*$3; n[$2]++ }
     END { for (k in s) { m = s[k]/n[k]; v = ss[k]/n[k] - m*m; if (v < 0) v = 0;
           printf "  %-30s n=%-5d mean=%.2f A  sd=%.2f\n", k, n[k], m, sqrt(v) } }' "$OUT"
