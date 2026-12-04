"""Two directed arcs on a cardinal, origin-centred synthetic RAS hemisphere."""
from dataclasses import dataclass

import numpy as np


AXES = {"left preauricular": (-1, 0, 0), "right preauricular": (1, 0, 0),
        "nasion": (0, 1, 0), "inion": (0, -1, 0), "Cz": (0, 0, 1)}


@dataclass(frozen=True)
class Arc:
    direction: str
    length_cm: float
    points_mm: np.ndarray


def _arc(start, end, radius, direction):
    angle = np.arctan2(np.linalg.norm(np.cross(start, end)), np.dot(start, end))
    # Normalized chord interpolation samples the minor great-circle arc.
    samples = np.linspace(start, end, 65)
    samples /= np.linalg.norm(samples, axis=1)[:, None]
    points = radius * samples
    return Arc(direction, radius * angle / 10, points)


def directed_arcs(origin, landmarks_mm, target_mm, radius_mm):
    """Return consecutive origin→junction and junction→target arcs; see README."""
    if origin not in AXES or origin == "Cz":
        raise ValueError("select left/right preauricular, nasion or inion")
    if not np.isscalar(radius_mm) or not np.isfinite(radius_mm) or radius_mm <= 0:
        raise ValueError("expected positive finite synthetic radius in mm")
    for name, axis in AXES.items():
        point = np.asarray(landmarks_mm.get(name), dtype=float)
        if point.shape != (3,) or not np.allclose(point / radius_mm, axis, atol=1e-10, rtol=0):
            raise ValueError(f"missing or invalid synthetic landmark: {name}")
    target = np.asarray(target_mm, dtype=float) / radius_mm
    if (target.shape != (3,) or not np.isfinite(target).all() or target[2] <= 0
            or abs(np.linalg.norm(target) - 1) > 1e-10):
        raise ValueError("target must lie on the open upper synthetic hemisphere")

    start = np.asarray(AXES[origin], dtype=float)
    # The vertical reference plane contains start and Cz. Removing the
    # transverse component finds its upper intersection with the target plane.
    along = int(np.argmax(abs(start)))
    transverse = 1 - along
    junction = target.copy()
    junction[transverse] = 0
    junction /= np.linalg.norm(junction)
    opposite = next(name for name, axis in AXES.items() if np.array_equal(axis, -start))
    if target[transverse] == 0:
        second = "junction to target (coincident)"
    else:
        side = next(name for name, axis in AXES.items()
                    if axis[transverse] == np.sign(target[transverse]))
        second = f"junction to target toward {side}"
    return (_arc(start, junction, radius_mm, f"{origin} to junction toward {opposite}"),
            _arc(junction, target, radius_mm, second))
