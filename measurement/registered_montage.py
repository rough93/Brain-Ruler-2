"""Batch geometry for explicitly registered scalp electrodes. CSV is written to stdout."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import sys

import numpy as np

if __package__:
    from .native_surface import INPUT_ERRORS, load_surfaces, measure_surfaces
else:
    from native_surface import INPUT_ERRORS, load_surfaces, measure_surfaces


def vector(value, name):
    if not isinstance(value, list) or any(type(n) not in (int, float) for n in value):
        raise ValueError(f"{name} requires three finite numbers")
    array = np.asarray(value)
    if array.shape != (3,) or array.dtype.kind not in "ifu" or not np.isfinite(array).all():
        raise ValueError(f"{name} requires three finite numbers")
    return array.astype(float)


def csv_text(value):
    # Encode punctuation-, whitespace- or control-led text as an explicitly
    # textual cell. Numeric geometry columns bypass this function.
    encoded = json.dumps(value, ensure_ascii=True)[1:-1]
    if encoded and not encoded[0].isalnum():
        return "'" + encoded
    return encoded


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate JSON field")
        result[key] = value
    return result


def batch(session, document, montage_digest, source_digest, target_digest, *, source_witnesses=None):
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
        bounded = type(uncertainty) in (int, float) and 0 <= uncertainty <= sys.float_info.max
        row = dict(label=label, side=csv_text(side) if isinstance(side, str) else "",
                   position_uncertainty_mm=uncertainty if bounded else "",
                   source_mesh_sha256=source_digest, target_mesh_sha256=target_digest,
                   source_role="scalp electrode", target_role="declared pial mesh",
                   world_frame=document["space"], reference_sha256=digest, xform_code=code,
                   montage_sha256=montage_digest, registration_provenance=csv_text(provenance))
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
            if not bounded:
                raise ValueError("missing or invalid position uncertainty")
            offset = (xyz-origin) @ right
            if side not in ("left", "right", "midline"):
                raise ValueError("unresolved laterality")
            if ((side == "left" and offset >= -uncertainty) or
                    (side == "right" and offset <= uncertainty) or
                    (side == "midline" and abs(offset) > uncertainty + 1e-8)):
                raise ValueError("declared side inconsistent or unresolved within uncertainty")
            result = measure_surfaces(session, "scalp", xyz, require_unique_target=True,
                                      include_source_witness=source_witnesses is not None)
            if source_witnesses is not None:
                source_witnesses[label] = result["source_witness_mm"]
            row.update(zip(("endpoint_x_mm", "endpoint_y_mm", "endpoint_z_mm"), result["closest_point_mm"]))
            row.update(distance_mm=result["distance_mm"], valid=True)
        except ValueError as error:
            row["reason"] = str(error)
        records.append(row)
    return records


def read_montage(path, session, source_digest, target_digest, *, source_witnesses=None):
    raw = Path(path).read_bytes()
    return batch(session, json.loads(raw, object_pairs_hook=unique_keys),
                 hashlib.sha256(raw).hexdigest(), source_digest, target_digest, source_witnesses=source_witnesses)


def write_records(stream, records):
    writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n", quoting=csv.QUOTE_ALL)
    writer.writeheader()
    writer.writerows(dict(row, label=csv_text(row["label"])) for row in records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("structural", "scalp", "pial", "montage"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    try:
        # Hash the exact NPZ bytes that the session decodes.
        scalp, pial = args.scalp.read_bytes(), args.pial.read_bytes()
        session = load_surfaces(args.structural, io.BytesIO(scalp), io.BytesIO(pial))
        records = read_montage(args.montage, session, hashlib.sha256(scalp).hexdigest(),
                               hashlib.sha256(pial).hexdigest())
    except INPUT_ERRORS as error:
        parser.error(str(error))
    write_records(sys.stdout, records)
    return int(any(not r["valid"] for r in records))


if __name__ == "__main__":
    raise SystemExit(main())
