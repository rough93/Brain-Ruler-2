"""Convert a provenance-linked FreeSurfer triangle surface to native viewer NPZ."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tempfile

import nibabel as nib
import numpy as np

if __package__:
    from .native_surface import INPUT_ERRORS, read_surface
    from .nifti_measure import aligned, load_volume
else:
    from native_surface import INPUT_ERRORS, read_surface
    from nifti_measure import aligned, load_volume


def digest(path):
    with open(path, "rb") as stream:
        hashed = hashlib.sha256()
        for block in iter(lambda: stream.read(1048576), b""):
            hashed.update(block)
        return hashed.hexdigest()


def convert(surface, orig, structural, role, output):
    if role not in ("scalp", "pial"):
        raise ValueError("declare the scalp or pial role")
    reference = nib.load(orig)
    if not isinstance(reference, nib.MGHImage) or len(reference.shape) != 3:
        raise ValueError("expected a 3D FreeSurfer MGH/MGZ reference")
    # NiBabel supplies default geometry if the stored RAS flag is zero.
    with nib.openers.ImageOpener(str(orig)) as stream:
        raw = stream.read(30)
    if len(raw) != 30 or int.from_bytes(raw[28:30], "big", signed=True) <= 0:
        raise ValueError("missing stored FreeSurfer scanner geometry")
    volume, affine, code = load_volume(structural)
    header = reference.header
    scanner = header.get_vox2ras()
    if (code != 1 or reference.shape != volume.shape or
            not aligned(scanner, affine, volume.shape)):
        raise ValueError("expected matching shape and scanner-anatomical NIfTI grid")
    with open(surface, "rb") as stream:
        if stream.read(3) != bytes.fromhex("fffffe"):
            raise ValueError("expected a binary FreeSurfer triangle surface")
    vertices, faces, info = nib.freesurfer.read_geometry(str(surface), read_metadata=True)
    if info.get("valid", "").split("#")[0].strip() != "1":
        raise ValueError("missing valid surface volume geometry footer")
    if not np.array_equal(info["volume"], volume.shape):
        raise ValueError("surface footer dimensions differ from reference")
    directions = np.column_stack([info[key] for key in ("xras", "yras", "zras")])
    spacing = info["voxelsize"]
    if (np.any(spacing <= 0) or not np.allclose(directions.T @ directions, np.eye(3),
                                                atol=1e-5, rtol=0)):
        raise ValueError("invalid surface footer axes or spacing")
    basis = directions * spacing
    footer = nib.affines.from_matvec(basis, info["cras"] - basis @ (info["volume"] / 2))
    if not aligned(footer, scanner, volume.shape):
        raise ValueError("surface footer scanner grid differs from reference")
    transform = scanner @ np.linalg.inv(header.get_vox2ras_tkr())
    structural_hash = digest(structural)
    with tempfile.TemporaryDirectory(dir=Path(output).parent) as work:
        tmp = Path(work) / "validated.npz"
        np.savez(tmp, vertices=nib.affines.apply_affine(transform, vertices), faces=faces,
                 space="NIfTI-RAS+-mm", role=role, xform_code=code, reference_sha256=structural_hash)
        read_surface(tmp, role, structural_hash, code, np.linalg.inv(affine), volume.shape)
        receipt = dict(role=role, surface_sha256=digest(surface), orig_sha256=digest(orig),
                       structural_sha256=structural_hash, output_sha256=digest(tmp),
                       surface_to_scanner_mm=transform.tolist())
        os.link(tmp, output)  # publish validated output only if the destination is new
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("surface", "orig", "structural", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--role", required=True, choices=("scalp", "pial"))
    try:
        print(json.dumps(convert(**vars(parser.parse_args())), allow_nan=False))
    except INPUT_ERRORS + (np.linalg.LinAlgError, RuntimeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
