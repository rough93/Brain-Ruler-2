"""Batch geometry for explicitly registered scalp electrodes. CSV is written to stdout."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from measurement.native_surface import INPUT_ERRORS, load_surfaces, measure_surfaces


def vector(value, name):
    array = np.asarray(value)
    if array.shape != (3,) or array.dtype.kind not in "ifu" or not np.isfinite(array).all():
        raise ValueError(f"{name} requires three finite numbers")
    return array.astype(float)


def batch(session, document, montage_digest):
    _, digest, code = session
    if (document["space"] != "NIfTI-RAS+-mm" or document["reference_sha256"] != digest
            or type(document["xform_code"]) is not int or document["xform_code"] != code):
        raise ValueError("montage and structural reference frames differ")
    provenance = document["registration_provenance"]
    if not isinstance(provenance, str) or not provenance.strip():
        raise ValueError("registration provenance required")
    plane = document["midsagittal_plane"]
    origin = vector(plane["point_mm"], "midplane point")
    right = vector(plane["right_unit_normal"], "rightward normal")
    if abs(np.linalg.norm(right) - 1) > 1e-8 or right[0] <= 0:
        raise ValueError("expected a rightward unit normal in RAS+")
    electrodes = document["electrodes"]
    if not isinstance(electrodes, list) or not electrodes:
        raise ValueError("expected a nonempty electrode list")
    labels = set()
    points = set()
    records = []
    for electrode in electrodes:
        label = electrode["label"]
        if not isinstance(label, str) or not label.strip() or label.strip().casefold() in labels:
            raise ValueError("missing or duplicate electrode label")
        labels.add(label.strip().casefold())
        side = electrode.get("side")
        uncertainty = electrode.get("position_uncertainty_mm")
        row = dict(label=label, side=side, position_uncertainty_mm=uncertainty,
                   source_role="scalp electrode", target_role="declared pial mesh",
                   world_frame=document["space"], reference_sha256=digest, xform_code=code,
                   montage_sha256=montage_digest, registration_provenance=provenance)
        for prefix in ("electrode", "endpoint"):
            row.update({f"{prefix}_{axis}_mm": "" for axis in "xyz"})
        row.update(distance_mm="", valid=False, reason="")
        try:
            xyz = vector(electrode.get("xyz_mm"), "electrode XYZ")
        except ValueError as error:
            row["reason"] = str(error)
            records.append(row)
            continue
        if tuple(xyz) in points:
            raise ValueError("duplicate electrode position")
        points.add(tuple(xyz))
        row.update(zip(("electrode_x_mm", "electrode_y_mm", "electrode_z_mm"), xyz))
        try:
            if type(uncertainty) not in (int, float) or not np.isfinite(uncertainty) or uncertainty < 0:
                raise ValueError("missing or invalid position uncertainty")
            offset = (xyz-origin) @ right
            if side not in ("left", "right", "midline"):
                raise ValueError("unresolved laterality")
            if ((side == "left" and offset >= -uncertainty) or
                    (side == "right" and offset <= uncertainty) or
                    (side == "midline" and abs(offset) > uncertainty + 1e-8)):
                raise ValueError("declared side inconsistent or unresolved within uncertainty")
            result = measure_surfaces(session, "scalp", xyz)
            row.update(zip(("endpoint_x_mm", "endpoint_y_mm", "endpoint_z_mm"), result["closest_point_mm"]))
            row.update(distance_mm=result["distance_mm"], valid=True)
        except ValueError as error:
            row["reason"] = str(error)
        records.append(row)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("structural", "scalp", "pial", "montage"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    try:
        session = load_surfaces(args.structural, args.scalp, args.pial)
        raw = args.montage.read_bytes()
        records = batch(session, json.loads(raw), hashlib.sha256(raw).hexdigest())
    except INPUT_ERRORS as error:
        parser.error(str(error))
    writer = csv.DictWriter(sys.stdout, fieldnames=records[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return int(any(not r["valid"] for r in records))


if __name__ == "__main__":
    raise SystemExit(main())
