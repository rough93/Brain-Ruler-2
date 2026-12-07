"""Offline simultaneous meridian-midpoint diagnostic on an indexed world-mm mesh."""
from dataclasses import dataclass
from itertools import combinations

import numpy as np

from .cutter import cut_section
from .section import match_section


@dataclass(frozen=True)
class Refinement:
    point_mm: np.ndarray
    iterations: int
    residuals_mm: tuple
    step_mm: float


def _refine(seed, midpoint, tolerance_mm, max_iterations):
    point = seed
    seen = [point]
    for iteration in range(1, max_iterations + 1):
        sagittal = midpoint(("Nz", "Iz"), point)
        proposal = midpoint(("LPA", "RPA"), sagittal)
        # Neither generating cut is evidence of both balances at the proposal.
        residuals = tuple(float(np.linalg.norm(proposal - midpoint(pair, proposal)))
                          for pair in (("Nz", "Iz"), ("LPA", "RPA")))
        step = float(np.linalg.norm(proposal - point))
        if max(step, *residuals) <= tolerance_mm:
            return Refinement(proposal, iteration, residuals, step)
        if any(np.linalg.norm(proposal - old) <= tolerance_mm for old in seen):
            raise ValueError("cycle or stalled refinement with unresolved residual")
        seen.append(proposal)
        point = proposal
    raise ValueError("iteration limit reached")


def adaptive_cz(vertices, faces, eligible_faces, landmarks, seeds_mm, *, ras_axes,
                mesh_frame, landmark_frame, resolution_mm, tolerance_mm=1e-4,
                max_iterations=25):
    """Return three converged diagnostics in seed order or raise ValueError."""
    if (not np.isfinite(tolerance_mm) or not np.isfinite(resolution_mm)
            or not 0 < tolerance_mm < resolution_mm
            or type(max_iterations) is not int or max_iterations < 1):
        raise ValueError("invalid numerical bounds")
    if set(landmarks) != {"Nz", "Iz", "LPA", "RPA"}:
        raise ValueError("four named landmarks required")
    seeds = np.asarray(seeds_mm, float)
    if (seeds.shape != (3, 3) or not np.isfinite(seeds).all()
            or min(np.linalg.norm(a-b) for a,b in combinations(seeds, 2)) <= resolution_mm):
        raise ValueError("three separated finite crown seeds required")
    axes = np.asarray(ras_axes, float)
    marks = np.asarray(list(landmarks.values()), float)
    if axes.shape != (3,3) or marks.shape != (4,3) or not np.isfinite(marks).all():
        raise ValueError("invalid axes or landmarks")
    # Seed cues may be off surface, but must lie over the central superior crown.
    local = (seeds - marks.mean(axis=0)) @ axes.T
    spans = np.ptp(marks @ axes.T, axis=0)
    heights = (np.asarray(vertices) - marks.mean(axis=0)) @ axes[2]
    if (np.any(abs(local[:, :2]) > spans[:2]/4)
            or np.any(abs(local[:, 2] - heights.max()) > heights.max()/4)):
        raise ValueError("seed outside crown window")

    def midpoint(pair, via):
        start, end = (landmarks[key] for key in pair)
        cut = cut_section(vertices, faces, eligible_faces, start=start, end=end, via=via)
        arc = match_section(cut.points, cut.edges, cut.eligible, landmarks, pair,
                            via=via, ras_axes=axes, mesh_frame=mesh_frame,
                            landmark_frame=landmark_frame, resolution_mm=resolution_mm)
        return arc.midpoint_mm

    runs = tuple(_refine(seed, midpoint, tolerance_mm, max_iterations) for seed in seeds)
    if any(np.linalg.norm(a.point_mm-b.point_mm) > tolerance_mm
           for a,b in combinations(runs, 2)):
        raise ValueError("converged starts disagree")
    return runs
