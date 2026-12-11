# Individual Metabolic Connectivity from FDG-PET

This repository contains the supporting Python code for computing individualized metabolic brain networks from $^{18}\text{F}$-FDG PET imaging data.

The implementation strictly follows the methodology described in:
> **A Novel Individual Metabolic Brain Network for $^{18}\text{F}$-FDG PET Imaging**\
> Huang S-Y, Hsu J-L, Lin K-J and Hsiao I-T (2020)\
> *Frontiers in Neuroscience*, 14:344. doi: [10.3389/fnins.2020.00344](https://doi.org/10.3389/fnins.2020.00344)

## Overview & How It Works

The script (`mcutils.py`) extracts an individual metabolic connectivity matrix for a patient by utilizing a baseline cohort of Healthy Controls (HC). The pipeline consists of the following steps:

1. **SUVR Normalization:** The input PET scan is normalized to a Standardized Uptake Value Ratio (SUVR) map using the entire cerebellum as the reference region.
2. **Anatomical Parcelation:** Mean values are extracted from a set of predefined Regions of Interest (ROIs) using a spatial atlas (e.g., the Automated Anatomical Labeling - AAL atlas).
3. **Weight Matrix (ESD) Calculation:** An Exponential Similarity Degree (ESD) is computed for each pair of ROIs. The ESD measures how much the patient's inter-regional relationship deviates from or aligns with the Healthy Control population baseline.
4. **Individual Network Construction:** The final individual metabolic connectivity matrix is obtained by performing an element-wise multiplication of the individual ESD weight matrix and the group-level HC correlation matrix.

*Note: All input NIfTI files (patient scans, healthy control scans, atlas, and cerebellum mask) **must** be spatially normalized into a standard stereotactic space (e.g., MNI space) prior to running the script.*

## Related Publications

This framework has been applied in the following studies:

> **Metabolic connectivity as a predictor of surgical outcome in mesial temporal lobe epilepsy**\
> Strýček O, Říha P, Kojan M, Řehák Z and Brázdil M (2024)\
> *Epilepsia Open*, 9(1):187–199. doi: [10.1002/epi4.12853](https://doi.org/10.1002/epi4.12853)

> **Metabolic connectivity and memory in mesial temporal lobe epilepsy**\
> Strýček O, Říha P, Kojan M, Brichtová E, Hummelová Z, Řehák Z and Brázdil M (2026)\
> *Brain Communications*, 8(5):fcag365. doi: [10.1093/braincomms/fcag365](https://doi.org/10.1093/braincomms/fcag365)

## Repository Structure

* `mcutils.py` - Core Python script containing the `PetParcelator` and `MetabolicConnectivity` classes.
* `cerebellum.nii.gz` - Binary reference mask for SUVR scaling.
* `AAL.nii.gz` - Anatomical atlas used for brain parcelation.

## License & Disclaimer

This project is licensed under the **MIT License**.

You are free to use, modify, and distribute this software for academic, personal, or commercial purposes.

**Disclaimer:** This software is provided "as is", without warranty of any kind, express or implied. It was implemented based on the referenced methodology for research purposes. The authors hold no liability for any claims, damages, or other liability arising from its use.
