#!/usr/bin/env bash
# run_spatial_all.sh -- everything from the Dec 2 meeting, in one go (about 10-40 min).
#  1. mif_spatial.py data   : spatial analysis of all 29 mIF slides (composition, tumour/stroma infiltration,
#                             neighbourhood enrichment for every pair of cell types at 25/50/100 um), one value per mouse
#  2. mif_spatial.py model  : the same metrics on the model snapshots (day 14 start, day 21 end)
#  3. mif_spatial.py report : male vs female tests at every day with multiple-testing correction (q values),
#                             Excel sheet with ALL results, figures, summary.txt (model compared on every data result)
#  4. model_cd8_check.py    : model CD8 numbers over time (total + subtypes, male vs female), CD8 in core / periphery /
#                             outside over time, and the data CD8-count figure (days 7, 14, 21)
# Run:  cd ~/CD16_NK92_project && git pull --no-edit && nohup bash run_spatial_all.sh > spatial_all.log 2>&1 &
# Watch: tail -f ~/CD16_NK92_project/spatial_all.log      Results: SPPARKS_Sex_Bias/spatial_out/
cd ~/CD16_NK92_project/SPPARKS_Sex_Bias || exit 1
source /gpfs0/scratch/miniforge3/24.11.2/etc/profile.d/conda.sh 2>/dev/null && conda activate CD16_v2 2>/dev/null
OUT=spatial_out; DATA=zihai_data/Processed_Zihai_Data; mkdir -p $OUT
for d in "$DATA" runs_spatial21 runs_big/prod; do [ -e "$d" ] || echo "WARNING: $d not found"; done
echo "=== 1/4 imaging data ($(date +%T))";  python3 ../mif_spatial.py data "$DATA" $OUT || exit 1
echo "=== 2/4 model snapshots ($(date +%T))"; python3 ../mif_spatial.py model runs_spatial21 $OUT
echo "=== 3/4 statistics + Excel ($(date +%T))"; python3 ../mif_spatial.py report $OUT 2>&1 | grep -v -i warning
echo "=== 4/4 model CD8 checks ($(date +%T))"; python3 ../model_cd8_check.py runs_big/prod runs_spatial21 $OUT
echo "=== done ($(date +%T)). Results in SPPARKS_Sex_Bias/$OUT :"; ls $OUT $OUT/figures
