import os
import logging
import warnings

import numpy as np
import pandas as pd

from aicsimageio import AICSImage

from scipy.ndimage import binary_dilation

from skimage.filters import threshold_otsu, gaussian
from skimage.measure import label, regionprops
from skimage.morphology import disk, remove_small_objects
from skimage.color import label2rgb
from skimage import exposure
from skimage.io import imsave
from skimage.segmentation import find_boundaries

from cellpose import models

warnings.filterwarnings("ignore")

# ============================================================
# FOLDERS
# ============================================================

BASE_FOLDER = r"D:\Cellpose_dapi2"

INPUT_FOLDER = os.path.join(
    BASE_FOLDER,
    "raw_czi"
)

OUTPUT_FOLDER = os.path.join(
    BASE_FOLDER,
    "Results"
)

OVERLAY_DIR = os.path.join(
    OUTPUT_FOLDER,
    "Overlays"
)

os.makedirs(OUTPUT_FOLDER, exist_ok=True)
os.makedirs(OVERLAY_DIR, exist_ok=True)

LOG_FILE = os.path.join(
    OUTPUT_FOLDER,
    "analysis_log.txt"
)

EXCEL_FILE = os.path.join(
    OUTPUT_FOLDER,
    "PCNT_CC10_DAPI_Analysis.xlsx"
)

# ============================================================
# SETTINGS
# ============================================================

USE_GPU = True

CELL_EXPANSION_PIXELS = 15

CC10_THRESHOLD_FACTOR = 1.5

MIN_PCNT_SIZE = 5

# ============================================================
# LOGGING
# ============================================================

logging.basicConfig(
    filename=LOG_FILE,
    level=logging.INFO,
    filemode="w",
    format="%(asctime)s - %(levelname)s - %(message)s"
)

# ============================================================
# CELLPOSE
# ============================================================

print("Loading Cellpose model...")

model = models.CellposeModel(
    gpu=USE_GPU
)

print("Cellpose model loaded.")

# ============================================================
# STORAGE
# ============================================================

summary_results = []
cell_results = []
puncta_results = []

# ============================================================
# FUNCTIONS
# ============================================================

def normalize(img):

    img = img.astype(np.float32)

    p1 = np.percentile(img, 1)
    p99 = np.percentile(img, 99)

    img = exposure.rescale_intensity(
        img,
        in_range=(p1, p99)
    )

    if img.max() > 0:
        img = img / img.max()

    return img


def nearest_cell(centroid, centroids):

    nearest = None
    min_dist = np.inf

    for cell_id, ccent in centroids.items():

        dist = np.linalg.norm(
            np.array(centroid) -
            np.array(ccent)
        )

        if dist < min_dist:
            min_dist = dist
            nearest = cell_id

    return nearest


def load_czi_channels(filepath):

    img = AICSImage(filepath)

    data = img.get_image_data("CYX")

    if data.shape[0] < 4:
        raise ValueError(
            f"Expected >=4 channels, found {data.shape[0]}"
        )

    pcnt = data[0].astype(np.float32)
    cc10 = data[2].astype(np.float32)
    dapi = data[3].astype(np.float32)

    return pcnt, cc10, dapi


# ============================================================
# FIND IMAGES
# ============================================================

files = []

for root, dirs, filenames in os.walk(INPUT_FOLDER):

    for file in filenames:

        if file.lower().endswith(
            (".czi", ".tif", ".tiff")
        ):

            files.append(
                os.path.join(root, file)
            )

print(f"\nFound {len(files)} image(s)\n")

for f in files:
    print(os.path.basename(f))

logging.info(
    f"Found {len(files)} files"
)

# ============================================================
# MAIN LOOP
# ============================================================

for file_path in files:

    filename = os.path.splitext(
        os.path.basename(file_path)
    )[0]

    try:

        print(
            f"\nProcessing: {filename}"
        )

        logging.info(
            f"Processing {filename}"
        )

        # ----------------------------------------------------
        # LOAD CHANNELS
        # ----------------------------------------------------

        pcnt, cc10, dapi = load_czi_channels(
            file_path
        )

        # ----------------------------------------------------
        # DAPI SEGMENTATION
        # ----------------------------------------------------

        result = model.eval(
            dapi,
            diameter=None
        )

        masks = result[0]

        nuclei_ids = np.unique(
            masks
        )

        nuclei_ids = nuclei_ids[
            nuclei_ids > 0
        ]

        total_nuclei = len(
            nuclei_ids
        )

        print(
            f"Nuclei detected: {total_nuclei}"
        )

        props = regionprops(
            masks
        )

        centroids = {}

        cell_cc10_status = {}

        cell_pcnt_counts = {}

        cc10_positive_cells = 0

        cc10_threshold = (
            np.median(cc10)
            * CC10_THRESHOLD_FACTOR
        )

        # ----------------------------------------------------
        # CELL ANALYSIS
        # ----------------------------------------------------

        for region in props:

            cid = region.label

            nucleus_mask = (
                masks == cid
            )

            expanded = binary_dilation(
                nucleus_mask,
                structure=disk(
                    CELL_EXPANSION_PIXELS
                )
            )

            mean_cc10 = np.mean(
                cc10[expanded]
            )

            cc10_positive = (
                mean_cc10 >
                cc10_threshold
            )

            if cc10_positive:
                cc10_positive_cells += 1

            centroids[cid] = (
                region.centroid
            )

            cell_cc10_status[cid] = (
                cc10_positive
            )

            cell_pcnt_counts[cid] = 0

            cell_results.append({

                "Image": filename,
                "Cell_ID": cid,
                "CC10_Mean": mean_cc10,
                "CC10_Positive": cc10_positive,
                "PCNT_Count": 0

            })

        # ----------------------------------------------------
        # PCNT DETECTION
        # ----------------------------------------------------

        pcnt_smooth = gaussian(
            pcnt,
            sigma=1
        )

        pcnt_thresh = threshold_otsu(
            pcnt_smooth
        )

        pcnt_binary = (
            pcnt_smooth >
            pcnt_thresh
        )

        pcnt_binary = remove_small_objects(
            pcnt_binary,
            min_size=MIN_PCNT_SIZE
        )

        puncta_labels = label(
            pcnt_binary
        )

        puncta_props = regionprops(
            puncta_labels,
            intensity_image=pcnt
        )

        total_pcnt = 0
        total_cc10_pcnt = 0

        # ----------------------------------------------------
        # ASSIGN PUNCTA
        # ----------------------------------------------------

        for idx, punctum in enumerate(
            puncta_props
        ):

            total_pcnt += 1

            puncta_id = idx + 1

            cell_id = nearest_cell(
                punctum.centroid,
                centroids
            )

            if cell_id is not None:

                cell_pcnt_counts[
                    cell_id
                ] += 1

            cc10_status = (
                cell_cc10_status.get(
                    cell_id,
                    False
                )
            )

            if cc10_status:
                total_cc10_pcnt += 1

            puncta_results.append({

                "Image": filename,
                "Puncta_ID": puncta_id,
                "Cell_ID": cell_id,
                "CC10_Positive": cc10_status,
                "Area": punctum.area,
                "Mean_Intensity": punctum.mean_intensity,
                "Integrated_Intensity":
                    punctum.area *
                    punctum.mean_intensity

            })

        # ----------------------------------------------------
        # UPDATE CELL COUNTS
        # ----------------------------------------------------

        start_index = (
            len(cell_results)
            - total_nuclei
        )

        for i in range(
            start_index,
            len(cell_results)
        ):

            cid = cell_results[i][
                "Cell_ID"
            ]

            cell_results[i][
                "PCNT_Count"
            ] = cell_pcnt_counts[cid]

        cc10_with_pcnt = 0

        for cid in nuclei_ids:

            if (
                cell_cc10_status[cid]
                and
                cell_pcnt_counts[cid] > 0
            ):
                cc10_with_pcnt += 1

        # ----------------------------------------------------
        # SUMMARY
        # ----------------------------------------------------

        summary_results.append({

            "Image": filename,
            "DAPI_Nuclei": total_nuclei,
            "CC10_Positive_Cells": cc10_positive_cells,
            "Percent_CC10":
                (
                    cc10_positive_cells /
                    max(total_nuclei, 1)
                ) * 100,
            "Total_PCNT_Puncta": total_pcnt,
            "PCNT_in_CC10_Cells": total_cc10_pcnt,
            "PCNT_per_CC10_Cell":
                total_cc10_pcnt /
                max(cc10_positive_cells, 1),
            "Percent_CC10_with_PCNT":
                (
                    cc10_with_pcnt /
                    max(cc10_positive_cells, 1)
                ) * 100
        })

        # ----------------------------------------------------
        # RGB OVERLAY
        # ----------------------------------------------------

        rgb = np.zeros(
            (
                dapi.shape[0],
                dapi.shape[1],
                3
            ),
            dtype=np.float32
        )

        rgb[:, :, 0] = normalize(pcnt)
        rgb[:, :, 1] = normalize(cc10)
        rgb[:, :, 2] = normalize(dapi)

        imsave(
            os.path.join(
                OVERLAY_DIR,
                filename + "_RGB.png"
            ),
            (rgb * 255).astype(np.uint8)
        )

        # ----------------------------------------------------
        # DAPI SEG OVERLAY
        # ----------------------------------------------------

        seg_overlay = label2rgb(
            masks,
            image=normalize(dapi),
            bg_label=0
        )

        imsave(
            os.path.join(
                OVERLAY_DIR,
                filename + "_DAPI_SEG.png"
            ),
            (seg_overlay * 255).astype(np.uint8)
        )

        # ----------------------------------------------------
        # PCNT PUNCTA OVERLAY
        # ----------------------------------------------------

        pcnt_norm = normalize(pcnt)

        pcnt_overlay = np.dstack([
            pcnt_norm,
            pcnt_norm,
            pcnt_norm
        ])

        boundaries = find_boundaries(
            puncta_labels,
            mode="outer"
        )

        pcnt_overlay[
            boundaries
        ] = [1, 0, 0]

        for punctum in puncta_props:

            y, x = map(
                int,
                punctum.centroid
            )

            y1 = max(0, y - 2)
            y2 = min(
                pcnt.shape[0],
                y + 3
            )

            x1 = max(0, x - 2)
            x2 = min(
                pcnt.shape[1],
                x + 3
            )

            pcnt_overlay[
                y1:y2,
                x1:x2
            ] = [1, 1, 0]

        imsave(
            os.path.join(
                OVERLAY_DIR,
                filename +
                "_PCNT_Puncta.png"
            ),
            (pcnt_overlay * 255).astype(
                np.uint8
            )
        )

        logging.info(
            f"Completed {filename}"
        )

    except Exception as e:

        print(
            f"ERROR: {filename}"
        )

        print(e)

        logging.exception(
            f"Failed: {filename}"
        )

# ============================================================
# EXPORT RESULTS
# ============================================================

summary_df = pd.DataFrame(
    summary_results
)

cell_df = pd.DataFrame(
    cell_results
)

puncta_df = pd.DataFrame(
    puncta_results
)

with pd.ExcelWriter(
    EXCEL_FILE,
    engine="openpyxl"
) as writer:

    summary_df.to_excel(
        writer,
        sheet_name="Summary",
        index=False
    )

    cell_df.to_excel(
        writer,
        sheet_name="Per_Cell",
        index=False
    )

    puncta_df.to_excel(
        writer,
        sheet_name="Per_Puncta",
        index=False
    )

print("\nAnalysis Complete")

print(f"\nExcel : {EXCEL_FILE}")
print(f"Log   : {LOG_FILE}")
print(f"QC    : {OVERLAY_DIR}")

logging.info(
    "Analysis completed successfully."
)
