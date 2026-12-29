#!/usr/bin/env bash
# run_samerate.sh -- SI control #1: same input rate for mature CD8+ T cells in males and females.
#
# In the standard runs the female differs from the male in four ways:
#   (1) no AR+ recruitment (no sequestration)
#   (2) Tm (mature CD8) recruitment is higher:      6.87204 / 0.63
#   (3) Tp (progenitor) recruitment is higher:      6.87204 / 0.63
#   (4) Tp -> Tm differentiation is twice as fast
# Two female conditions are run here, both on the female day-14 slide:
#   female_sameTm     only (2) is set to the male value
#   female_malerates  (2), (3) and (4) are all set to the male values
# AR+ recruitment stays off in both, so the female still has no sequestration.
#
# Submit:     cd ~/CD16_NK92_project && git pull --no-edit && NSEED=40 bash run_samerate.sh
# Aggregate:  bash run_samerate.sh agg
set -uo pipefail
cd ~/CD16_NK92_project/SPPARKS_Sex_Bias || { echo "repo not found"; exit 1; }
SRC=rsc_out_2026-07-03
BIN="$PWD/spk_sexbias"
NSEED="${NSEED:-40}"
TIME="${TIME:-24:00:00}"
PART="${PART:-}"
ROOT=runs_big/samerate
SLIDE=d14_F_4_SPPARKS_init

if [ "${1:-}" = "agg" ]; then
  source /gpfs0/scratch/miniforge3/24.11.2/etc/profile.d/conda.sh 2>/dev/null && conda activate CD16_v2 2>/dev/null
  python3 - "$ROOT" <<'PY'
import glob, math, sys
root=sys.argv[1]
def fold(f):
    col=first=last=None; tlast=0
    for line in open(f, errors="ignore"):
        s=line.split()
        if not s: continue
        if "sum(i1)" in s: col=s.index("sum(i1)"); continue
        if col is not None and len(s)>col:
            try:
                t=float(s[0]); v=float(s[col])
                if first is None: first=v
                last=v; tlast=t
            except ValueError: pass
    return last/first if first and last and tlast>=1000 else None
MALE, FEMALE = 2.3793, 1.5456
print("standard:           male %.4f  female %.4f  ratio %.2f" % (MALE, FEMALE, MALE/FEMALE))
for cond in ("female_sameTm","female_malerates"):
    fs=sorted(glob.glob(f"{root}/{cond}/s*/log.spparks"))
    vs=[x for x in (fold(f) for f in fs) if x]
    if vs:
        m=sum(vs)/len(vs); sd=math.sqrt(sum((x-m)**2 for x in vs)/(len(vs)-1)) if len(vs)>1 else 0
        print(f"{cond:18s}  n={len(vs):3d} of {len(fs)}  mean fold={m:.4f} SD={sd:.4f}   male/this = {MALE/m:.2f}")
    else:
        print(f"{cond:18s}  no finished runs yet ({len(fs)} started)")
PY
  exit 0
fi

[ -x "$BIN" ] || { echo "build first"; exit 1; }
for cond in female_sameTm female_malerates; do
  base=$ROOT/$cond
  mkdir -p "$base"
  # awk program that turns the male deck (in.full) into this female variant
  if [ "$cond" = female_sameTm ]; then
    AWK='{ if ($0 ~ /recruitment/ && $0 !~ /app_style/){ if($0 ~ /AR\+/)$6=0; else if($0 ~ /Tp recruitment/)$6=$6/0.63 }
           if ($0 ~ /Tp differentiation/ && $0 !~ /app_style/){ if($0 ~ /AR\+ Tm/)$6=0; else $6=$6*2 } print }'
  else
    AWK='{ if ($0 ~ /recruitment/ && $0 !~ /app_style/){ if($0 ~ /AR\+/)$6=0 }
           if ($0 ~ /Tp differentiation/ && $0 !~ /app_style/){ if($0 ~ /AR\+ Tm/)$6=0 } print }'
  fi
  printf '%s\n' "$AWK" > "$base/variant.awk"
  # show the rates this variant will use
  echo "== $cond =="
  awk -f "$base/variant.awk" "$SRC/in.full" | grep -E "^add_rxn +(7|8|11|19) " | sed 's/^/     /'
  cat > "$base/array.sh" <<EOF
#!/usr/bin/env bash
#SBATCH --job-name=${cond}
#SBATCH --array=1-$NSEED
#SBATCH --time=$TIME
#SBATCH --ntasks=1
#SBATCH --output=$base/slurm_%A_%a.out
${PART:+#SBATCH --partition=$PART}
module load foss/2023a
seed=\$((9000 + SLURM_ARRAY_TASK_ID))
d=$PWD/$base/s\$seed
mkdir -p "\$d/sex_bias_initialization_files"
cp -f "$PWD/$SRC/sex_bias_initialization_files/$SLIDE" "\$d/sex_bias_initialization_files/"
sed "/^seed/ s/[0-9][0-9]*/\$seed/ ; s|read_sites.*|read_sites sex_bias_initialization_files/$SLIDE|" \\
    "$PWD/$SRC/in.full" | awk -f "$PWD/$base/variant.awk" > "\$d/in.simulation"
cd "\$d"; mpirun -np 1 "$BIN" < in.simulation > log.spparks 2>&1
EOF
  if [ "${DRY:-0}" = 1 ]; then echo "   (dry run, not submitted)"; else
    sbatch "$base/array.sh" && echo "   submitted $cond x$NSEED"; fi
done
echo
echo "watch:      squeue -u \$USER"
echo "when done:  bash run_samerate.sh agg"
