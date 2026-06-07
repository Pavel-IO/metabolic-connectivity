import numpy
import math
from pathlib import Path
from nilearn.image import load_img, resample_to_img, new_img_like


class PetParcelator:
    def __init__(self, cerebellum_file, atlas_file, atlas_indexes):
        self.cerebellum_file = cerebellum_file
        self.atlas_indexes = atlas_indexes
        self.atlas_img = load_img(atlas_file)

    def suvr(self, src_img):
        """
        Normalizes the source PET image to the Standardized Uptake Value Ratio (SUVR)
        using the cerebellum as the reference region.
        """
        mask_resampled = resample_to_img(self.cerebellum_file, src_img, interpolation='nearest')
        src_data = src_img.get_fdata()
        mean_cerebellum = numpy.mean(src_data[mask_resampled.get_fdata() > 0.5])
        return new_img_like(src_img, src_data / mean_cerebellum)

    def parcelate(self, scaled_img):
        """
        Extracts the mean for each predefined Region of Interest (ROI) from the atlas.
        """
        scaled_resampled = resample_to_img(scaled_img, self.atlas_img, interpolation='continuous')
        data_vol = scaled_resampled.get_fdata()
        atlas_vol = numpy.rint(self.atlas_img.get_fdata()).astype(int)
        return [float(numpy.mean(data_vol[atlas_vol == idx])) for idx in self.atlas_indexes]

    def suvr_and_parcelate(self, src_file):
        src_img = load_img(src_file)
        return self.parcelate(self.suvr(src_img))

class MetabolicConnectivity:
    """
    Computes individual metabolic connectivity matrices based on the exponential
    similarity degree (ESD) relative to a Healthy Control (HC) baseline group.
    Implementation follows Huang et al. 2020 (10.3389/fnins.2020.00344).
    """

    def __init__(self, parcelator, hc_files):
        """
        Initializes the baseline statistics using Healthy Control (HC) data.
        """
        self.parcelator = parcelator

        # Compute HC group baseline statistics
        A = numpy.array([self.parcelator.suvr_and_parcelate(hc_file) for hc_file in hc_files])
        self.hc_mean = numpy.mean(A, axis=0)
        self.hc_std = numpy.std(A, ddof=1, axis=0)
        self.hc_Mij = numpy.corrcoef(A.T)

    def calc_w(self, values):
        """
        Calculate weight matrix.
        """
        n = len(values)
        w = numpy.zeros((n, n))
        for i in range(n):
            for j in range(n):
                # Pooled standard deviation for ROI i and ROI j
                s_p = math.sqrt((self.hc_std[i]**2 + self.hc_std[j]**2)/2)
                # Exponential similarity degree (ESD) between ROI i and ROI j
                esd_ij = abs((values[i] - self.hc_mean[i]) - (values[j] - self.hc_mean[j])) / s_p
                # Weight calculation
                w[i,j] = 1 - (math.exp(2 * esd_ij) - 1) / (math.exp(2*esd_ij) + 1)
        return w

    def calc_m(self, w):
        """
        Derives the Exponential Similarity Degree (ESD) weight matrix (W),
        reflecting the inter-regional metabolic similarity relative to the HC cohort.
        """
        return w * self.hc_Mij

    def compute_individual_conn(self, patient_file):
        """
        Constructs the final individualized metabolic connectivity network by weighting
        the group-level HC correlation network with the individual similarity matrix.
        """
        values = self.parcelator.suvr_and_parcelate(patient_file)
        W = self.calc_w(values)
        M = self.calc_m(W)
        return M


selected_rois = [
    2001, 2002, 2101, 2102, 2111, 2112, 2201, 2202, 2211, 2212, 2301, 2302, 2311, 2312, 2321, 2322,
    2331, 2332, 2401, 2402, 2501, 2502, 2601, 2602, 2611, 2612, 2701, 2702, 3001, 3002, 4001, 4002,
    4011, 4012, 4021, 4022, 4101, 4102, 4111, 4112, 4201, 4202, 5001, 5002, 5011, 5012, 5021, 5022,
    5101, 5102, 5201, 5202, 5301, 5302, 5401, 5402, 6001, 6002, 6101, 6102, 6201, 6202, 6211, 6212,
    6221, 6222, 6301, 6302, 6401, 6402, 7001, 7002, 7011, 7012, 7021, 7022, 7101, 7102, 8101, 8102,
    8111, 8112, 8121, 8122, 8201, 8202, 8211, 8212, 8301, 8302,
]
cerebellum_file = 'cerebellum.nii.gz'
atlas_file = 'AAL.nii.gz'


if __name__ == '__main__':
    # =====================================================================
    # EXAMPLE USAGE / README
    #
    # Note: All input images (patient scans, healthy control scans,
    # and the anatomical atlas) MUST be pre-registered into the same
    # standard stereotactic space (e.g., MNI space). Failure to normalize
    # images prior to running this script will result in incorrect
    # brain parcelation and false connectivity values.
    #
    # Calculation strictly follows: 10.3389/fnins.2020.00344
    # =====================================================================

    hc_files = ['file1.nii', 'file2.nii', 'file3.nii']  # Replace with actual HC file paths
    patient_file = 'patient.nii'  # Replace with actual patient file path

    parcelator = PetParcelator(cerebellum_file, atlas_file, selected_rois)
    conn = MetabolicConnectivity(parcelator, hc_files)
    M = conn.compute_individual_conn(patient_file)
    numpy.savetxt('patient_mc_conn.csv', M)
