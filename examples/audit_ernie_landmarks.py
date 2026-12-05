"""Report Ernie-specific frame and directional outer-skin checks without emitting coordinates."""
import argparse
import csv
import hashlib
from pathlib import Path

import nibabel as nib
import numpy as np

# Ernie native voxel axes point posterior, superior, right, respectively.
VIEWS = {"Nz": (0, -1), "Iz": (0, 1), "LPA": (2, -1), "RPA": (2, 1), "Cz": (1, 1)}


def outer_distance(labels, point, axis, sign):
    """Distance in unit voxels to a subset of externally visible skin faces."""
    rays = np.moveaxis(labels, axis, -1)
    occupied = rays != 0
    depth = (occupied.argmax(axis=-1) if sign < 0 else
             rays.shape[-1] - 1 - occupied[..., ::-1].argmax(axis=-1))
    skin = np.take_along_axis(rays, depth[..., None], axis=-1)[..., 0] == 5
    ij = np.argwhere(skin)
    if not len(ij):
        raise ValueError("no externally visible scalp-labelled faces")
    lateral = np.maximum(np.abs(ij - np.delete(point, axis)) - .5, 0)
    normal = depth[skin] + .5 * sign - point[axis]
    return float(np.sqrt((lateral*lateral).sum(axis=1) + normal*normal).min())


def rows(path, kind):
    found = {}
    with path.open(newline="") as stream:
        for row in csv.reader(stream):
            if row[0] == kind and row[-1] in VIEWS:
                if row[-1] in found:
                    raise ValueError(f"duplicate {kind} {row[-1]}")
                xyz = np.asarray(row[1:4], float)
                if xyz.shape != (3,) or not np.isfinite(xyz).all():
                    raise ValueError("invalid XYZ")
                found[row[-1]] = xyz
    return found


def audit(folder, positions):
    for name, digest in {
        "T1.nii.gz": "bf53e74da73b0faa8d9e7bf8831365530b00de0479a9fe410a303f2127896e81",
        "final_tissues.nii.gz": "53efead2a2dc4b030e036a2ab85caf95be206dce0f021bd1b64ad77a39443b82",
        }.items():
        if hashlib.sha256((folder / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"unexpected Ernie reference: {name}")
    image = nib.load(folder / "final_tissues.nii.gz")
    labels = np.asarray(image.dataobj)[..., 0]
    inverse = np.linalg.inv(image.affine)

    def distance(name, xyz):
        return outer_distance(labels, nib.affines.apply_affine(inverse, xyz), *VIEWS[name])

    csv_hashes = {
        "EEG10-10_Cutini_2011.csv": "4e492df81dfaae0726d47d5c10e52526e4a16c949044408756e4f5758150051d",
        "EEG10-10_Neuroelectrics.csv": "49e691679e85515fc2311017251de8c807bee99773a21a838bca8bc8efdcfee2",
        "EEG10-10_UI_Jurak_2007.csv": "4ad8b6ed64430da721eedbbe03aa2a773813ddbdd93fa1165c1230e50591137c",
        "EEG10-20_Okamoto_2004.csv": "47da8e5f126e6ab97fdd015730f1a5b16a5f2d43c4713c78a7b89951812ef062",
        "EEG10-20_extended_SPM12.csv": "68d90872f4e5e3a55656f52ed7985a763208c103106854e2046b9b16792c6c6d",
        "Fiducials.csv": "34112ad1518e1eeae286bd7b35d05f356952a4def70d41ebd4b9de4b387bb2ef",
        "easycap_BC_TMS64_X21.csv": "0e81855dfd4128b4e3f8ffeb67bc4776e807c976a925f81178dea3039e8cfab1",
    }
    for name, digest in csv_hashes.items():
        if hashlib.sha256((positions / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"unexpected montage or fiducial file: {name}")
    fid = rows(positions / "Fiducials.csv", "Fiducial")
    if set(fid) != set(VIEWS) - {"Cz"}:
        raise ValueError("unexpected fiducial inventory")
    for name, xyz in fid.items():
        print(f"{name} exterior-face upper bound {distance(name, xyz):.3f} mm")
    candidates = []
    matching = []
    for filename in csv_hashes:
        path = positions / filename
        refs = rows(path, "ReferenceElectrode")
        if "Cz" in refs:
            group = rows(path, "Fiducial")
            delta = max(np.linalg.norm(group[n]-fid[n]) for n in fid)
            candidates.append(refs["Cz"])
            if delta == 0:
                matching.append(refs["Cz"])
            print(f"{path.name}: max four-fiducial difference {delta:.3f} mm; "
                  f"Cz exterior-face upper bound {distance('Cz', refs['Cz']):.3f} mm")
    if len(candidates) != 5:
        raise ValueError("expected five montage Cz candidates")
    print(f"Matching fiducial sets: {len(matching)}; maximum Cz separation "
          f"{max(np.linalg.norm(a-b) for a in matching for b in matching):.3f} mm")
    print(f"Maximum Cz separation {max(np.linalg.norm(a-b) for a in candidates for b in candidates):.3f} mm")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m2m_ernie", type=Path)
    parser.add_argument("eeg_positions", type=Path)
    args = parser.parse_args()
    audit(args.m2m_ernie, args.eeg_positions)
