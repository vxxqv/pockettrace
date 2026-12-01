"""Orthorhombic periodic geometry and proper least-squares protein alignment."""

from dataclasses import dataclass
import numpy as np

from .gro import box_lengths


def minimum_image(delta, box, *, require_unique=False):
    lengths = box_lengths(box)
    values = np.asarray(delta, dtype=float)
    if values.ndim == 0 or values.shape[-1] != 3 or not np.isfinite(values).all():
        raise ValueError("periodic displacements require finite xyz triples")
    image = values - lengths * np.floor(values / lengths + 0.5)
    if require_unique and np.any(np.isclose(np.abs(image), lengths * 0.5, rtol=0, atol=1e-12)):
        raise ValueError("ambiguous periodic image at half a box length")
    return image


def points(xyz):
    result = np.asarray(xyz, dtype=float)
    if result.ndim != 2 or result.shape[1] != 3 or not len(result) or not np.isfinite(result).all():
        raise ValueError("expected a nonempty array of finite Cartesian coordinates")
    return result


def rmsd(mobile, reference):
    a, b = points(mobile), points(reference)
    if a.shape != b.shape:
        raise ValueError("RMSD selections have different shapes")
    return float(np.sqrt(np.mean(np.sum((a - b) ** 2, axis=1))))


@dataclass(frozen=True)
class RigidTransform:
    rotation: np.ndarray
    translation: np.ndarray

    def apply(self, xyz):
        return points(xyz) @ self.rotation + self.translation


def fit_protein(mobile, reference):
    """Return the proper rotation and translation from mobile onto reference, using row vectors."""
    a, b = points(mobile), points(reference)
    if a.shape != b.shape or len(a) < 3:
        raise ValueError("protein fit needs the same set of at least three atoms")
    center_a, center_b = a.mean(axis=0), b.mean(axis=0)
    covariance = (a - center_a).T @ (b - center_b)
    u, singular, vt = np.linalg.svd(covariance)
    if singular[0] == 0 or singular[1] <= singular[0] * 1e-12:
        raise ValueError("collinear or degenerate protein fit")
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rotation = u @ vt
    return RigidTransform(rotation, center_b - center_a @ rotation)


def unwrap_chain(xyz, box, max_step_nm):
    wrapped = points(xyz)
    if not np.isfinite(max_step_nm) or max_step_nm <= 0:
        raise ValueError("the maximum chain step must be positive")
    steps = minimum_image(np.diff(wrapped, axis=0), box, require_unique=True)
    if np.any(np.linalg.norm(steps, axis=1) > max_step_nm):
        raise ValueError("C-alpha chain is discontinuous under the declared periodic image")
    return np.vstack((wrapped[0], wrapped[0] + np.cumsum(steps, axis=0)))


def ca_rmsf(series):
    """Root mean squared distance from each atom's temporal mean, in nm."""
    xyz = np.asarray(series, dtype=float)
    if xyz.ndim != 3 or xyz.shape[0] < 3 or xyz.shape[1] == 0 or xyz.shape[2] != 3 or not np.isfinite(xyz).all():
        raise ValueError("RMSF requires at least three valid, aligned frames")
    return np.sqrt(np.mean(np.sum((xyz - xyz.mean(axis=0)) ** 2, axis=2), axis=0))
