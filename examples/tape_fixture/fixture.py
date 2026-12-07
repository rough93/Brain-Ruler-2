"""Generate nominal phantom files or score separately reduced physical observations."""
import argparse
import csv
import hashlib
import json
import math
import random
from itertools import product
from pathlib import Path

import numpy as np
from measurement.route_phantom import phantom, routes

STARTS = ("left preauricular", "right preauricular", "nasion", "inion")
KEY = ("operator", "round", "start", "target")
LIMITS = {"turn_error_mm": 3, "leg1_abs_error_mm": 3, "leg2_abs_error_mm": 3,
          "endpoint_error_mm": 2, "max_trace_deviation_mm": 5,
          "paired_turn_error_mm": 3, "paired_leg1_error_mm": 3, "paired_leg2_error_mm": 3}
FIELDS = [*KEY, "status", *LIMITS, "uncertainty_mm"]


def schedule():
    rng = random.Random(2301)
    for operator, repeat in product(("A", "B"), ("1", "2")):
        block = list(product(STARTS, ("T1", "T2")))
        rng.shuffle(block)
        for start, target in block:
            yield operator, repeat, start, target


def generate(folder):
    folder.mkdir(exist_ok=False, parents=True)
    operator = folder / "operator"
    operator.mkdir()
    assessor = folder / "assessor"
    assessor.mkdir()
    v, faces, anchors, target = phantom()
    a,b,c = v[faces].transpose(1,0,2)
    inward = np.einsum("ij,ij->i", np.cross(b-a,c-a), a) < 0
    faces[inward] = faces[inward, ::-1]
    mesh = operator / "outer-mm.obj"
    with mesh.open("w", newline="\n") as out:
        out.write("# Nominal closed exterior. XYZ in mm. Import at 1:1.\n")
        np.savetxt(out, v, fmt="v %.12f %.12f %.12f")
        np.savetxt(out, faces+1, fmt="f %d %d %d")
    # Mirror the unit-sphere parameter before applying the narrower left radius.
    mirror = v[target]*[-62/72,1,1]
    hits = np.flatnonzero(np.linalg.norm(v-mirror,axis=1)<1e-8)
    if len(hits) != 1:
        raise ValueError("Missing unique second fixture target")
    targets = {"T1":target, "T2":hits[0]}
    keys = {"registration_A":[-80,-60,-110], "registration_B":[-30,-60,-110],
            "registration_C":[-80,25,-110], "held_out_D":[60,40,-110]}
    layout = dict(units="mm", axes=["right","anterior","superior"], center=[0,0,0],
                  mesh_sha256=hashlib.sha256(mesh.read_bytes()).hexdigest(),
                  surface_marks={k:dict(vertex_zero_based=int(i),xyz=v[i].tolist())
                                 for k,i in {**anchors,**targets,"superior":v[:,2].argmax()}.items()},
                  nominal_base_marks=keys, nominal_datum_spacing_A_to_B_mm=50,
                  capture_scale_check=dict(reference="separate independently measured 50 mm bar",
                                           comparison="captured endpoint distance in mm versus measured length"),
                  registration=dict(fit_marks=["registration_A", "registration_B", "registration_C"],
                                    transform="rigid", scale=1, rotation_determinant=1,
                                    score_mark="held_out_D", score="Euclidean residual in mm",
                                    maximum_residual_mm=1))
    (operator/"layout.json").write_text(json.dumps(layout,indent=2))
    paths = {t:{k:[p.tolist() for p in legs] for k,legs in routes(v,faces,anchors,i).items()}
             for t,i in targets.items()}
    (assessor/"nominal_tracks_mm.json").write_text(json.dumps(paths))
    with (assessor/"trials.csv").open("w",newline="") as out:
        writer = csv.DictWriter(out,FIELDS)
        writer.writeheader()
        writer.writerows(dict(zip(KEY,key)) for key in schedule())


def score(path):
    expected = set(schedule())
    results = {}
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != FIELDS:
            raise ValueError("Unexpected trial columns")
        for row in reader:
            key = tuple(row[k] for k in KEY)
            if key not in expected or key in results:
                raise ValueError("Unexpected or duplicate trial")
            status = row["status"]
            if status in ("unresolved","bridged"):
                outcome = "fail"
            elif status == "":
                outcome = "pending"
            elif status == "resolved":
                values = [float(row[k]) for k in LIMITS]
                u = float(row["uncertainty_mm"])
                if any(not math.isfinite(x) or x<0 for x in [*values,u]):
                    raise ValueError("Invalid error or uncertainty")
                margins = [x-limit for x,limit in zip(values,LIMITS.values())]
                outcome = ("fail" if max(margins)>u else
                           "inconclusive" if max(margins)>-u else "pass")
            else:
                raise ValueError("Unexpected observation status")
            results[key] = outcome
    if set(results) != expected:
        raise ValueError("Expected the complete 32-trial roster")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["generate","score"])
    parser.add_argument("path",type=Path)
    args = parser.parse_args()
    if args.action == "generate":
        generate(args.path)
    else:
        for key,result in score(args.path).items():
            print(*key,result,sep="\t")
