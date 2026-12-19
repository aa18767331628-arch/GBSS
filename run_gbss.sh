#!/usr/bin/env bash
# Modified gray matter-based spatial statistics (GBSS).
# Adapted from the Nazeri NODDI-GBSS framework (https://github.com/arash-n/GBSS).
set -euo pipefail

usage() {
  echo "Usage: bash run_gbss.sh INPUT_DIR DESIGN_DIR NEW_OUTPUT_DIR PERMUTATIONS [TEMPLATE_JOBS]"
  echo "See README.md for input names, model provenance and parameters."
}
if [[ ${1:-} == -h || ${1:-} == --help ]]; then usage; exit 0; fi
[[ $# -ge 4 && $# -le 5 ]] || { usage >&2; exit 2; }
IN=$(realpath "$1"); DESIGN=$(realpath "$2"); OUT=$(realpath -m "$3")
PERMS=$4; JOBS=${5:-4}
[[ "$PERMS" =~ ^[1-9][0-9]*$ && "$JOBS" =~ ^[1-9][0-9]*$ ]] || exit 2
[[ ! -e "$OUT" ]] || { echo "Choose a new output directory: $OUT" >&2; exit 2; }
: "${FSLDIR:?Set FSLDIR and activate the ANTs environment first}"
export FSLOUTPUTTYPE=NIFTI_GZ
for cmd in tbss_1_preproc fslmaths fslstats fslmerge fslinfo Atropos ImageMath \
           antsMultivariateTemplateConstruction2.sh antsApplyTransforms tbss_skeleton distancemap randomise; do
  command -v "$cmd" >/dev/null || { echo "Missing command: $cmd" >&2; exit 1; }
done
METRICS=(FA MD AD RD MK AK RK MKT KFA NDI ODI FISO fwDKI_FA fwDKI_MD fwDKI_AD fwDKI_RD fwDKI_FW)
STAT_METRICS=(FA MD AD RD MK AK RK MKT KFA NDI ODI fwDKI_FA fwDKI_MD fwDKI_AD fwDKI_RD fwDKI_FW)
GM_THR=0.65; GROUP_SUPPORT=0.20; COVERAGE=0.70
SIGMA=2; FILL_SUPPORT=0.05; FINAL_COVERAGE=0.995
REF_STANDARD="$FSLDIR/data/standard/MNI152_T1_1mm_brain.nii.gz"
ZERO_STANDARD="$FSLDIR/data/standard/LowerCingulum_1mm.nii.gz"
for f in "$IN/subjects.tsv" "$DESIGN/design_subjects.tsv" "$DESIGN/design.mat" \
         "$DESIGN/design.con" "$REF_STANDARD" "$ZERO_STANDARD"; do
  [[ -s "$f" ]] || { echo "Missing input: $f" >&2; exit 1; }
done
mapfile -t IDS < <(awk -F '\t' 'NR>1 && $1!="" {print $1}' "$IN/subjects.tsv")
N=${#IDS[@]}
(( N > 1 )) || { echo 'At least two subject IDs are required' >&2; exit 1; }
[[ $(printf '%s\n' "${IDS[@]}" | sort -u | wc -l) -eq "$N" ]] || { echo 'Duplicate subject IDs' >&2; exit 1; }
# Match the 4D order to the rows of the supplied GLM design.
diff -q <(printf '%s\n' "${IDS[@]}") <(awk -F '\t' 'NR>1{print $2}' "$DESIGN/design_subjects.tsv") >/dev/null || {
  echo 'Subject order does not match the design' >&2; exit 1;
}
[[ $(awk '$1=="/NumPoints"{print $2}' "$DESIGN/design.mat") == "$N" ]] || { echo 'Design row count mismatch' >&2; exit 1; }
for s in "${IDS[@]}"; do
  [[ "$s" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || { echo "Unsupported subject ID: $s" >&2; exit 1; }
  for m in "${METRICS[@]}"; do
    [[ -s "$IN/$m/${s}_${m}.nii.gz" ]] || { echo "Missing $m for $s" >&2; exit 1; }
  done
done

FA_PREP="$OUT/fa_preproc"; NATIVE="$OUT/native"; TEMPLATE="$OUT/template"
TISSUE="$OUT/warped_tissue_nn"; WARPED="$OUT/warped_metrics_nn"
STATS="$OUT/stats"; FILL="$OUT/filling"; FINAL="$OUT/final"; QC="$OUT/qc"; RESULTS="$OUT/randomise"
mkdir -p "$FA_PREP" "$NATIVE" "$TEMPLATE" "$TISSUE" "$WARPED" "$STATS" "$FILL" "$FINAL" "$QC" "$RESULTS"
printf '%s\n' "${IDS[@]}" > "$OUT/subject_order.txt"
printf 'n_subjects=%s\npermutations=%s\n' "$N" "$PERMS" > "$OUT/run_parameters.txt"

# 1. Tissue fractions and study-specific pseudo-T1 template.
for s in "${IDS[@]}"; do ln -s "$(realpath "$IN/FA/${s}_FA.nii.gz")" "$FA_PREP/${s}.nii.gz"; done
(cd "$FA_PREP" && tbss_1_preproc ./*.nii.gz) > "$OUT/tbss_1_preproc.log" 2>&1
for s in "${IDS[@]}"; do
  fa="$FA_PREP/FA/${s}_FA.nii.gz"; fw="$IN/fwDKI_FW/${s}_fwDKI_FW.nii.gz"; p="$NATIVE/$s"
  fslmaths "$fa" -bin "${p}_brain_mask"
  ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=1 Atropos -d 3 -a "$fa" -x "${p}_brain_mask.nii.gz" \
    -i 'KMeans[2]' -m '[0.3,1x1x1]' -o "[${p}_segmentation.nii.gz,${p}_class%02d.nii.gz]"
  m1=$(fslstats "$fa" -k "${p}_class01.nii.gz" -M)
  m2=$(fslstats "$fa" -k "${p}_class02.nii.gz" -M)
  awk -v a="$m1" -v b="$m2" 'BEGIN{exit !(b>a)}' || { echo "Class 02 is not high FA for $s" >&2; exit 1; }
  # Continuous WM posterior; continuous FW used as a CSF-like fraction proxy.
  fslmaths "${p}_class02.nii.gz" -mul "${p}_brain_mask.nii.gz" "${p}_WM_frac"
  fslmaths "$fw" -mul "${p}_brain_mask.nii.gz" "${p}_CSF_frac"
  fslmaths "${p}_WM_frac.nii.gz" -add "${p}_CSF_frac.nii.gz" -sub 1 -mul -1 -thr 0 \
    -mul "${p}_brain_mask.nii.gz" "${p}_GM_frac"
  ImageMath 3 "${p}_WM_l_component.nii.gz" GetLargestComponent "${p}_WM_frac.nii.gz"
  fslmaths "${p}_WM_frac.nii.gz" -mul "${p}_WM_l_component.nii.gz" -mul 2 "${p}_WM_con"
  fslmaths "${p}_GM_frac.nii.gz" -thr 0 "${p}_GM_con"
  fslmaths "${p}_GM_con.nii.gz" -add "${p}_WM_con.nii.gz" "${p}_pseudoT1"
  cp "${p}_pseudoT1.nii.gz" "$TEMPLATE/"
done
# Record the actual ordering of the template glob used by ANTs.
declare -A TEMPLATE_INDEX
files=("$TEMPLATE/"*_pseudoT1.nii.gz)
for i in "${!files[@]}"; do
  s=$(basename "${files[$i]}" _pseudoT1.nii.gz)
  TEMPLATE_INDEX["$s"]=$(printf '%04d' "$i")
  printf '%04d\t%s\n' "$i" "$s"
done > "$OUT/template_subject_order.tsv"
(cd "$TEMPLATE" && antsMultivariateTemplateConstruction2.sh \
  -d 3 -j "$JOBS" -c 2 -o D1_ -i 1 -k 1 -f 4x2x1 -s 2x1x0vox \
  -q 30x20x4 -t SyN -m CC -y 0 -r 1 -z "$REF_STANDARD" *_pseudoT1.nii.gz) \
  2>&1 | tee "$OUT/template.log"
REF="$TEMPLATE/D1_template0.nii.gz"
[[ -s "$REF" ]] || { echo 'Template not created' >&2; exit 1; }
warp_image() {
  local subject="$1" input="$2" output="$3" idx prefix
  idx=${TEMPLATE_INDEX[$subject]}; prefix="$TEMPLATE/D1_input${idx}-${subject}_pseudoT1"
  [[ -s "${prefix}-1Warp.nii.gz" && -s "${prefix}-0GenericAffine.mat" ]] || { echo "Missing transform for $subject" >&2; return 1; }
  ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=1 antsApplyTransforms -d 3 -e 0 -n NearestNeighbor \
    -i "$input" -r "$REF" -t "${prefix}-1Warp.nii.gz" -t "${prefix}-0GenericAffine.mat" -o "$output" --float
}
for s in "${IDS[@]}"; do
  for t in GM WM CSF; do warp_image "$s" "$NATIVE/${s}_${t}_frac.nii.gz" "$TISSUE/${s}_${t}.nii.gz"; done
  warp_image "$s" "$NATIVE/${s}_brain_mask.nii.gz" "$TISSUE/${s}_brain_mask.nii.gz"
done

# 2. GM skeleton and maximum-GM projection of all metrics.
merge_ordered() {
  local dir="$1" metric="$2" output="$3" subject
  local input_files=()
  for subject in "${IDS[@]}"; do input_files+=("$dir/${subject}_${metric}.nii.gz"); done
  fslmerge -t "$output" "${input_files[@]}"
  [[ $(fslinfo "$output" | awk '$1=="dim4"{print $2}') == "$N" ]] || { echo "4D size mismatch: $output" >&2; return 1; }
}
for t in GM WM CSF; do merge_ordered "$TISSUE" "$t" "$STATS/all_${t}.nii.gz"; done
fslmaths "$STATS/all_GM.nii.gz" -thr "$GM_THR" -bin -Tmean "$STATS/mean_GM.nii.gz"
fslmaths "$STATS/mean_GM.nii.gz" -thr "$GROUP_SUPPORT" -bin "$STATS/GM_mask.nii.gz"
tbss_skeleton -i "$STATS/mean_GM.nii.gz" -o "$STATS/GM_skeleton.nii.gz"
fslmaths "$STATS/GM_skeleton.nii.gz" -thr "$GM_THR" -bin "$STATS/GM_skeleton_${GM_THR}.nii.gz"
DIST="$STATS/GM_mean_skeleton_mask_dst.nii.gz"
fslmaths "$STATS/GM_mask.nii.gz" -mul -1 -add 1 -add "$STATS/GM_skeleton_${GM_THR}.nii.gz" "$DIST"
distancemap -i "$DIST" -o "$DIST"
fslmaths "$ZERO_STANDARD" -mul 0 "$STATS/zero.nii.gz"
tbss_skeleton -i "$STATS/mean_GM.nii.gz" -p "$GM_THR" "$DIST" "$STATS/zero.nii.gz" \
  "$STATS/all_GM.nii.gz" "$STATS/all_GM_skeletonised.nii.gz"
GENERAL="$STATS/mean_GM_skeleton_mask_general.nii.gz"
fslmaths "$STATS/all_GM_skeletonised.nii.gz" -thr "$GM_THR" -bin -Tmean -thr "$COVERAGE" -bin "$GENERAL"
project_metric() {
  local metric="$1"
  tbss_skeleton -i "$STATS/mean_GM.nii.gz" -p "$GM_THR" "$DIST" "$STATS/zero.nii.gz" \
    "$STATS/all_GM.nii.gz" "$STATS/all_${metric}_skeletonised.nii.gz" -a "$STATS/all_${metric}.nii.gz"
}
for t in WM CSF; do project_metric "$t"; done
for m in "${METRICS[@]}"; do
  mkdir -p "$WARPED/$m"
  for s in "${IDS[@]}"; do
    dst="$WARPED/$m/${s}_${m}.nii.gz"
    warp_image "$s" "$IN/$m/${s}_${m}.nii.gz" "$dst"
    fslmaths "$dst" -mas "$TISSUE/${s}_brain_mask.nii.gz" -nan "$dst"
  done
  merge_ordered "$WARPED/$m" "$m" "$STATS/all_${m}.nii.gz"
  project_metric "$m"
done
# Retain the source implementation's low-reliability mask operations.
fslmaths "$STATS/all_GM_skeletonised.nii.gz" -mul "$GENERAL" -uthr "$GM_THR" -bin "$STATS/all_low_reliability_GM.nii.gz"
fslmaths "$STATS/all_WM_skeletonised.nii.gz" -mul "$GENERAL" -thr 0.3 -bin "$STATS/all_low_reliability_WM.nii.gz"
fslmaths "$STATS/all_CSF_skeletonised.nii.gz" -mul "$GENERAL" -thr 0.4 -bin "$STATS/all_low_reliability_CSF.nii.gz"
LOWREL="$STATS/all_low_reliability.nii.gz"
fslmaths "$STATS/all_low_reliability_GM.nii.gz" -add "$STATS/all_low_reliability_WM.nii.gz" \
  -add "$STATS/all_low_reliability_CSF.nii.gz" -bin "$LOWREL"

# 3. Gaussian-weighted filling and common NDI-defined statistical mask.
GOOD="$FILL/all_good_mask.nii.gz"; SMOOTHED="$FILL/all_good_mask_s${SIGMA}.nii.gz"
SUPPORT="$FILL/all_fill_support.nii.gz"; SUPPORT_MASK="$FILL/fill_support_common_mask.nii.gz"
fslmaths "$LOWREL" -mul -1 -add "$GENERAL" "$GOOD"
fslmaths "$GOOD" -s "$SIGMA" "$SMOOTHED"
fslmaths "$SMOOTHED" -thr "$FILL_SUPPORT" -bin "$SUPPORT"
fslmaths "$SUPPORT" -Tmean -thr "$FINAL_COVERAGE" -bin -mul "$GENERAL" "$SUPPORT_MASK"
for m in "${METRICS[@]}"; do
  dir="$FILL/$m"; mkdir -p "$dir"
  fslmaths "$STATS/all_${m}_skeletonised.nii.gz" -mul "$GOOD" "$dir/good.nii.gz"
  fslmaths "$dir/good.nii.gz" -s "$SIGMA" "$dir/good_smoothed.nii.gz"
  fslmaths "$dir/good_smoothed.nii.gz" -div "$SMOOTHED" -nan "$dir/filler.nii.gz"
  fslmaths "$dir/filler.nii.gz" -mul "$LOWREL" -mul "$SUPPORT" -mul "$GENERAL" "$dir/fill_part.nii.gz"
  fslmaths "$dir/good.nii.gz" -add "$dir/fill_part.nii.gz" -mas "$SUPPORT_MASK" "$FINAL/all_${m}_filled.nii.gz"
done
MASK="$FINAL/mask.nii.gz"
fslmaths "$FINAL/all_NDI_filled.nii.gz" -thr 0.05 -bin -Tmean -thr "$FINAL_COVERAGE" -bin -mul "$GENERAL" "$MASK"
mask_vox=$(fslstats "$MASK" -V | awk '{print $1}')
(( mask_vox > 0 )) || { echo 'Final NDI mask is empty' >&2; exit 1; }
for m in "${METRICS[@]}"; do
  fslmaths "$FINAL/all_${m}_filled.nii.gz" -mas "$MASK" "$FINAL/all_${m}_filled.nii.gz"
done

# 4. Basic quality-control outputs and voxel-wise group comparisons.
printf 'mask_voxels=%s\n' "$mask_vox" >> "$OUT/run_parameters.txt"
printf 'metric\tmax_abs_difference_in_reliable_positions\tmin\tmax\n' > "$QC/metric_qc.tsv"
for m in "${METRICS[@]}"; do
  fslmaths "$FINAL/all_${m}_filled.nii.gz" -sub "$STATS/all_${m}_skeletonised.nii.gz" -abs -mul "$GOOD" -mas "$MASK" "$QC/${m}_reliable_absdiff.nii.gz"
  max_diff=$(fslstats "$QC/${m}_reliable_absdiff.nii.gz" -R | awk '{print $2}')
  read -r lo hi <<< "$(fslstats "$FINAL/all_${m}_filled.nii.gz" -R)"
  printf '%s\t%s\t%s\t%s\n' "$m" "$max_diff" "$lo" "$hi" >> "$QC/metric_qc.tsv"
done
# Nonzero fraction is descriptive QC, not a measure of fitting success.
fslmaths "$FINAL/all_FISO_filled.nii.gz" -bin -Tmean "$QC/FISO_nonzero_subject_fraction.nii.gz"
printf 'threshold\tvoxels\n' > "$QC/FISO_nonzero_coverage.tsv"
for thr in 0.50 0.90 0.995; do
  fslmaths "$QC/FISO_nonzero_subject_fraction.nii.gz" -thr "$thr" -bin -mas "$MASK" "$QC/FISO_nonzero_ge_${thr}.nii.gz"
  printf '%s\t%s\n' "$thr" "$(fslstats "$QC/FISO_nonzero_ge_${thr}.nii.gz" -V | awk '{print $1}')" >> "$QC/FISO_nonzero_coverage.tsv"
done
# FISO is retained for QC; the reported group-comparison family contains 16 metrics.
printf 'metric\tcontrast\tsignificant_voxels\tminimum_corrected_p\n' > "$RESULTS/summary.tsv"
for m in "${STAT_METRICS[@]}"; do
  mkdir -p "$RESULTS/$m"; prefix="$RESULTS/$m/gbss_${m}"
  randomise -i "$FINAL/all_${m}_filled.nii.gz" -o "$prefix" -m "$MASK" \
    -d "$DESIGN/design.mat" -t "$DESIGN/design.con" -n "$PERMS" --T2 > "$RESULTS/$m/randomise.log" 2>&1
  for c in 1 2; do
    corrp="${prefix}_tfce_corrp_tstat${c}.nii.gz"; sig="${prefix}_tfce_fwe_p05_tstat${c}.nii.gz"
    [[ -s "$corrp" && -s "${prefix}_tstat${c}.nii.gz" ]] || { echo "Missing randomise output for $m" >&2; exit 1; }
    fslmaths "$corrp" -thr 0.95 -bin -mas "$MASK" "$sig"
    n_sig=$(fslstats "$sig" -V | awk '{print $1}')
    min_p=$(fslstats "$corrp" -R | awk '{printf "%.6f",1-$2}')
    printf '%s\t%s\t%s\t%s\n' "$m" "$c" "$n_sig" "$min_p" >> "$RESULTS/summary.tsv"
  done
done
echo 'GBSS group-comparison workflow completed.'
