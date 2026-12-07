"""Write a local exploratory candidate diagnostic from verified prepared inputs."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import re
import tempfile
import zipfile

import numpy as np

from measurement.registered_montage import unique_keys, vector
from .montage import candidate_montage


def verified_bytes(path, expected):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("input SHA-256 mismatch")
    return raw


def report(manifest, manifest_sha256, mesh, output):
    if os.path.lexists(output):
        raise FileExistsError("output already exists")
    meta = json.loads(verified_bytes(manifest, manifest_sha256), object_pairs_hook=unique_keys)
    fields = {"schema", "frame", "units", "mesh_sha256", "ras_axes", "resolution_mm",
              "landmarks_mm", "seeds_mm"}
    if not isinstance(meta, dict) or set(meta) != fields or meta["schema"] != "cz-input-v1":
        raise ValueError("unexpected manifest schema or fields")
    frame = meta["frame"]
    if (not isinstance(frame, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,79}", frame)
            or meta["units"] != "mm" or type(meta["resolution_mm"]) not in (float, int)):
        raise ValueError("invalid frame, units or resolution")
    marks = meta["landmarks_mm"]
    if not isinstance(marks, dict) or set(marks) != {"Nz", "Iz", "LPA", "RPA"}:
        raise ValueError("expected four named landmarks")
    marks = {name: vector(value, name) for name, value in marks.items()}
    def rows(key):
        values = meta[key]
        if not isinstance(values, list) or len(values) != 3:
            raise ValueError(f"expected three rows in {key}")
        return np.stack([vector(row, key) for row in values])
    axes, seeds = rows("ras_axes"), rows("seeds_mm")
    raw = verified_bytes(mesh, meta["mesh_sha256"])
    names = {"vertices", "faces", "exterior_skin", "preserved_coverage", "role", "frame", "units"}
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        if sorted(archive.namelist()) != sorted(name+".npy" for name in names):
            raise ValueError("missing, duplicate or unexpected mesh members")
    with np.load(io.BytesIO(raw), allow_pickle=False) as data:
        for key, expected in (("frame", frame), ("units", "mm"), ("role", "exterior-scalp")):
            value = data[key]
            if value.shape != () or value.dtype.kind != "U" or value.item() != expected:
                raise ValueError(f"incompatible mesh {key}")
        v, f = data["vertices"], data["faces"]
        if (v.dtype.kind not in "ifu" or v.ndim != 2 or v.shape[1] != 3 or not len(v)
                or not np.isfinite(v).all() or f.ndim != 2 or f.shape[1] != 3):
            raise ValueError("invalid mesh arrays")
        skin, coverage = data["exterior_skin"], data["preserved_coverage"]
        for evidence in (skin, coverage):
            if evidence.dtype != bool or evidence.shape != (len(f),):
                raise ValueError("expected explicit boolean evidence per face")
    result = candidate_montage(v, f, skin & coverage, marks, seeds, ras_axes=axes,
                               mesh_frame=frame, landmark_frame=frame, resolution_mm=meta["resolution_mm"])
    def coordinates(points):
        return {name: point.tolist() for name, point in points.items()}
    diagnostic = dict(schema="cz-report-v1", scope="Exploratory / not measured / not validated for physical placement",
                      frame=frame, units="mm", ras_axes=axes.tolist(), resolution_mm=meta["resolution_mm"],
                      manifest_sha256=manifest_sha256, mesh_sha256=meta["mesh_sha256"],
                      sites_mm=coordinates(result.sites_mm), construction_anchors_mm=coordinates(result.anchors_mm),
                      refinements=[dict(seed_mm=seed.tolist(), point_mm=r.point_mm.tolist(),
                                        iterations=r.iterations, step_mm=r.step_mm,
                                        nz_iz_residual_mm=r.residuals_mm[0],
                                        lpa_rpa_residual_mm=r.residuals_mm[1])
                                   for seed, r in zip(seeds, result.refinements)])
    with tempfile.TemporaryDirectory(dir=output.parent) as directory:
        staged = Path(directory) / "report.json"
        staged.write_text(json.dumps(diagnostic, allow_nan=False, indent=2)+"\n", encoding="utf-8")
        os.link(staged, output)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "mesh", "output"):
        parser.add_argument("--"+name, required=True, type=Path)
    parser.add_argument("--manifest-sha256", required=True)
    args = parser.parse_args(argv)
    try:
        report(**vars(args))
    except (ValueError, OSError, OverflowError, zipfile.BadZipFile) as error:
        parser.exit(2, f"Input or output rejected: {error}\n")


if __name__ == "__main__":
    main()
