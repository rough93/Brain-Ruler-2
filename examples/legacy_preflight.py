"""Read-only preflight for one prepared Brain Ruler MATLAB subject folder."""
import argparse
import json
from pathlib import Path

import nibabel as nib
import numpy as np
from measurement.nifti_measure import aligned, load_mask_grid, load_volume, validate_head_extent


ROLES = {"T1":"subject_head", "c1":"subject_brain", "c4":"subject_skull", "c5":"subject_scalp"}


def check(folder, masks):
    if not folder.is_dir():
        raise ValueError("Expected an existing subject folder")
    report = {"legacy_inputs": {}, "workspace_files": [], "mask_pair_ready": False}
    reference = None
    for role, stem in ROLES.items():
        files = [folder/(stem+ext) for ext in (".nii",".nii.gz") if (folder/(stem+ext)).is_file()]
        if not files:
            report["legacy_inputs"][role] = "missing"
            continue
        if len(files) > 1:
            raise ValueError(f"Ambiguous {role}: both .nii and .nii.gz exist")
        data, affine, code = load_volume(files[0])
        if not np.isrealobj(data) or not np.isfinite(data).all():
            raise ValueError(f"{role}: invalid volume values")
        if reference is None:
            reference = data.shape, affine, code
        else:
            shape, ref_affine, ref_code = reference
            if data.shape != shape or code != ref_code or not aligned(affine, ref_affine, shape):
                raise ValueError(f"{role}: grid differs from first present legacy volume")
        report["legacy_inputs"][role] = {"file":files[0].name, "shape":data.shape,
                                          "spacing_mm":nib.affines.voxel_sizes(affine).tolist(),
                                          "transform_code":code}
    for name in (folder.name+"_preprocessed.mat", "main_cz.mat","main_scalp.mat","main_search.mat",
                 "BrainRuler2_"+folder.name+".mat","subjectprocessed.fig"):
        if (folder/name).is_file():
            report["workspace_files"].append(name)
    if masks:
        pair, affines, code = load_mask_grid(*masks)
        validate_head_extent(pair["head"])
        shape = pair["head"].shape
        if reference and (shape != reference[0] or code != reference[2]
                          or not aligned(affines["head"],reference[1],shape)):
            raise ValueError("Declared mask pair differs from legacy volume grid")
        report["mask_pair_ready"] = True
        report["next"] = "Open masks… with the declared head then brain mask. Verify anatomical roles visually."
    else:
        report["next"] = "Supply independently prepared full head and brain masks with --mask-pair HEAD BRAIN."
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--mask-pair",nargs=2,type=Path,metavar=("HEAD","BRAIN"))
    args = parser.parse_args()
    try:
        print(json.dumps(check(args.folder,args.mask_pair), indent=2))
    except (ValueError,OSError,nib.filebasedimages.ImageFileError) as error:
        parser.exit(2,f"Preflight failed: {error}\n")


if __name__ == "__main__":
    main()
