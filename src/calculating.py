import pandas as pd
import numpy as np
# For all functions that are purely number calculations


def equivalent_cylinder_radius(volume: float, length: float)  -> float:
    """ Calculate the equivalent cylinder radius, since radius is inconsistent across fiber
        
            - Data only has minimum radius, which can be less accurate
        """
    fiber_radius = np.sqrt(volume / (np.pi * length))
    return fiber_radius


def angles_to_vector(phi_deg, theta_deg):
    """ Turn the phi and theta values imported from dragonfly to vectors used for analysis"""

    phi   = np.deg2rad(phi_deg)
    theta = np.deg2rad(theta_deg)
    x = np.sin(phi) * np.cos(theta)
    y = np.sin(phi) * np.sin(theta)
    z = np.cos(phi)

    return np.column_stack([x, y, z])


def cross_basis(tangents: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """ Two perpendicular unit vectors spanning each slab's cross-sectional plane.
        Both the wall table and the lookup must call this, or their angles disagree. """
    ref = np.tile([0.0, 0.0, 1.0], (len(tangents), 1))
    ref[np.abs(tangents[:, 2]) > 0.9] = [1.0, 0.0, 0.0]   # avoid parallel-to-tangent

    e1 = ref - (ref * tangents).sum(axis=1)[:, None] * tangents
    e1 = e1 / np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(tangents, e1)
    return e1, e2