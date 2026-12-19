# GBSS for Multimodel Diffusion MRI

This repository provides a gray matter-based spatial statistics (GBSS) workflow for multimodel diffusion MRI. The pipeline includes tissue fraction estimation, population template construction, gray matter skeletonization, metric projection, filling, and voxel-wise statistical analysis. It follows the GBSS framework described by Nazeri et al. (2015).

## Scope

`run_gbss.sh` implements a compact GBSS workflow operating on precomputed diffusion parameter maps and a supplied group-comparison design. It does not include diffusion-image preprocessing, model fitting, TBSS, clinical correlation analysis, or design-matrix generation. No participant-level data are included.

The standalone script has undergone Bash syntax and usage checks; it has not been rerun on the original dataset.

## Requirements

- Linux, Bash 4 or later, standard command-line utilities
- FSL with `tbss_1_preproc`, `tbss_skeleton`, `randomise`, `distancemap` and FSL utilities
- ANTs with `Atropos`, `ImageMath`, `antsMultivariateTemplateConstruction2.sh` and `antsApplyTransforms`
- FSL standard reference images: `MNI152_T1_1mm_brain.nii.gz` and `LowerCingulum_1mm.nii.gz`
- Precomputed native diffusion-space parameter maps aligned to the corresponding FA image

Activate the FSL and ANTs environments before running the script. `FSLDIR` must be set. Record the FSL and ANTs versions used for each analysis.

## Inputs

Prepare an input directory with `subjects.tsv` and one subdirectory per metric. The first column of `subjects.tsv` contains subject IDs in the same order as the statistical design. For illustration only:

```text
subject  group
sub001   GroupA
sub002   GroupB
```

Use tabs as separators. File names follow the pattern `<subject>_<metric>.nii.gz`, for example `FA/sub001_FA.nii.gz`. Required metric directories are:

```text
FA MD AD RD MK AK RK MKT KFA NDI ODI FISO
fwDKI_FA fwDKI_MD fwDKI_AD fwDKI_RD fwDKI_FW
```

The `fwDKI_` prefix is a legacy input file-naming convention. In this workflow those five maps are the FWE-DTI-derived tissue FA, MD, AD, RD and free-water fraction, respectively (FAt, MDt, ADt, RDt and FW); the prefix does not indicate a free-water-corrected kurtosis model. Ensure the corresponding maps genuinely originate from the intended FWE-DTI fitting procedure. FISO is retained for descriptive QC, not included in the group-comparison metric family.

Prepare a design directory with FSL VEST-format `design.mat` and `design.con`, and a tab-delimited `design_subjects.tsv` with subject IDs in its second column and one header line. Its order must exactly match `subjects.tsv`. Specify covariates and contrast directions appropriate to the analysis design. For example, the two contrasts may represent GroupA > GroupB and GroupB > GroupA.

## Run

```bash
bash run_gbss.sh INPUT_DIR DESIGN_DIR NEW_OUTPUT_DIR PERMUTATIONS [TEMPLATE_JOBS]
```

Example:

```bash
bash run_gbss.sh ./input ./design ./gbss_output 10000 4
```

Specify the desired permutation count explicitly. The output directory must not already exist. The subject count is inferred from the input list, and all 4D volumes follow that list.

## Method and parameters

1. Preprocess FA edges with `tbss_1_preproc`; apply two-class Atropos segmentation. The high-FA posterior probability (class 02) estimates WM. Use the continuous FWE-DTI FW map as the CSF-like fraction proxy. Compute GM as `max(0, 1 - WM - FW)` within the FA-derived brain mask.
2. Generate pseudo-T1 contrast with GM, WM and CSF weights of 1, 2 and 0, applying a largest-component operation to the WM contribution. Construct a study-specific ANTs SyN template initialized from the FSL 1-mm MNI reference (`-i 1 -f 4x2x1 -s 2x1x0vox -q 30x20x4 -t SyN -m CC -y 0 -r 1`). Warp tissue and metric maps with nearest-neighbor interpolation.
3. Threshold individual GM fractions at 0.65, aggregate across subjects, skeletonize, and use the local maximum GM fraction to determine projection locations. Use those same locations for all metrics. The mean support mask uses a threshold of 0.20; the shared projected skeleton requires GM fraction at least 0.65 in at least 70% of subjects.
4. Identify lower-reliability positions based on low positive GM fractions (at most 0.65), WM fractions at least 0.30, or CSF-like fractions at least 0.40. Fill flagged positions using normalized Gaussian-weighted neighboring values within the common GM skeleton, sigma = 2 mm. The filling support threshold is 0.05 and the support coverage threshold is 0.995. Define the final statistical mask by requiring filled NDI of at least 0.05 in at least 99.5% of subjects. Use this same mask for all metrics. The low positive GM flag does not select exactly zero-valued GM voxels.
5. Save descriptive QC for all 17 maps, including the FISO nonzero subject fraction. Nonzero coverage is not equivalent to valid-fit coverage. Perform voxel-wise group comparisons for the 16 non-FISO metrics using FSL `randomise --T2` with the supplied design and specified permutation count. TFCE-FWE corrected probability maps are thresholded at `1-p >= 0.95` separately for each metric and contrast; no additional cross-metric correction is implemented here.

Tissue fractions are model-derived estimates. FW measurements on the skeleton are conditional on the tissue-selection procedure.

## Outputs

- `template/`: study-specific template and transformations
- `stats/`: tissue maps, GM skeleton and projected diffusion maps
- `final/`: filled diffusion metric maps and common statistical mask
- `qc/`: reliable-location comparison and FISO nonzero coverage
- `randomise/`: group-comparison t-statistic maps, corrected probability maps and significant masks
- `subject_order.txt`, `template_subject_order.tsv`, `run_parameters.txt`: run metadata

## Methodological references

- Nazeri A, et al. Functional consequences of neurite orientation dispersion and density in humans across the adult lifespan. *J Neurosci.* 2015;35(4):1753–1762. https://doi.org/10.1523/JNEUROSCI.3979-14.2015. Original GBSS framework: https://github.com/arash-n/GBSS.
- Pasternak O, et al. Free water elimination and mapping from diffusion MRI. *Magn Reson Med.* 2009;62:717–730. https://doi.org/10.1002/mrm.22055.
- Chen Y, Hong H, Nazeri A, Markus HS, Luo X. Cerebrospinal fluid-based spatial statistics: towards quantitative analysis of cerebrospinal fluid pseudodiffusivity. *Fluids Barriers CNS.* 2024;21:59. https://doi.org/10.1186/s12987-024-00559-z.

The GBSS methodology and related commands are credited to the original developers. Third-party tools remain subject to their own licenses.
