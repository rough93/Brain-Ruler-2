"""Source-only classical candidate composition on a caller-certified surface."""
from dataclasses import dataclass
import numpy as np

from .adaptive import adaptive_cz
from .cutter import cut_section
from .section import _ordered_arc


@dataclass(frozen=True)
class Candidate:
    sites_mm: dict
    anchors_mm: dict
    refinements: tuple


def _samples(curve, via, fractions, tolerance):
    delta = np.diff(curve, axis=0)
    lengths = np.linalg.norm(delta, axis=1)
    distance = np.r_[0., np.cumsum(lengths)]
    t = np.clip(np.sum((via-curve[:-1])*delta, axis=1)/lengths**2, 0, 1)
    hits = np.linalg.norm(curve[:-1]+t[:, None]*delta-via, axis=1) <= tolerance
    positions = (distance[:-1]+t*lengths)[hits]
    if not len(positions) or np.ptp(positions) > 2*tolerance:
        raise ValueError("missing or ambiguous intermediate site")
    fractions = np.asarray(fractions)
    before = fractions[fractions < .5].max()*distance[-1]
    after = fractions[fractions > .5].min()*distance[-1]
    if not before+tolerance < positions.min() <= positions.max() < after-tolerance:
        raise ValueError("intermediate site out of arc order")
    return np.column_stack([np.interp(fractions*distance[-1], distance, c) for c in curve.T])


def candidate_montage(vertices, faces, eligible_faces, landmarks, seeds_mm, *,
                      ras_axes, mesh_frame, landmark_frame, resolution_mm):
    runs = adaptive_cz(vertices, faces, eligible_faces, landmarks, seeds_mm,
                       ras_axes=ras_axes, mesh_frame=mesh_frame, landmark_frame=landmark_frame,
                       resolution_mm=resolution_mm)
    cz = runs[0].point_mm
    points = {**landmarks, "Cz": cz}
    right, anterior, superior = np.asarray(ras_axes)
    membership_mm = 1e-4  # Same numerical bound as the simultaneous midpoint check.

    def chain(start, middle, end, direction, labels, fractions):
        a, via, b = (np.asarray(points[k]) for k in (start, middle, end))
        chord = (b-a)/np.linalg.norm(b-a)
        cue = via-a - ((via-a) @ chord)*chord
        if cue @ direction <= resolution_mm:
            raise ValueError("incompatible anatomical branch")
        cut = cut_section(vertices, faces, eligible_faces, start=a, end=b, via=via)
        bound = resolution_mm if start in landmarks else membership_mm
        arc = _ordered_arc(cut.points, cut.edges, cut.eligible, a, b, chord,
                           cue/np.linalg.norm(cue), bound)
        samples = _samples(arc.points_mm, via, fractions, membership_mm)
        for label, xyz in zip(labels, samples):
            if label[-1].isdigit():
                side = -1 if int(label[-1]) % 2 else 1
                if side*((xyz-cz) @ right) <= membership_mm:
                    raise ValueError("wrong site laterality")
            sign = 1 if label.startswith("F") else -1 if label.startswith(("P","O")) else 0
            if sign and sign*((xyz-cz) @ anterior) <= membership_mm:
                raise ValueError("wrong anterior/posterior site")
            points[label] = xyz

    chain("Nz","Cz","Iz",superior,("Fpz","Fz","Pz","Oz"),(.1,.3,.7,.9))
    chain("LPA","Cz","RPA",superior,("T7","T8"),(.1,.9))
    chain("T7","Cz","T8",superior,("C3","C4"),(.25,.75))
    for side, temporal, labels in ((-1,"T7",("Fp1","F7","P7","O1")),
                                   (1,"T8",("Fp2","F8","P8","O2"))):
        chain("Fpz",temporal,"Oz",side*right,labels,(.1,.3,.7,.9))
    for prefix in ("F","P"):
        chain(prefix+"7",prefix+"z",prefix+"8",superior,(prefix+"3",prefix+"4"),(.25,.75))
    anchors = {name:points.pop(name) for name in ("Fpz","Oz")}
    return Candidate({k:v for k,v in points.items() if k not in landmarks}, anchors, runs)
