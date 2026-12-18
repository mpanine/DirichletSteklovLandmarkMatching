"""Landmark-circle refinement and cotangent operators for Dirichlet–Steklov maps."""

from collections import deque

import numpy as np
from scipy.sparse import coo_matrix


def volume_boundary(vertices, tets, landmarks):
    """Extract the oriented, compact surface and retain its volume vertex indices."""
    tets = np.array(tets, dtype=np.int64, copy=True)
    points = vertices[tets]
    a, b, c = np.moveaxis(points[:, 1:] - points[:, :1], 1, 0)
    negative = np.einsum('ij,ij->i', np.cross(a, b), c) < 0
    tets[negative, :2] = tets[negative, 1::-1]
    faces = tets[:, [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]].reshape(-1, 3)
    _, indices, counts = np.unique(np.sort(faces, axis=1), axis=0,
                                    return_index=True, return_counts=True)
    if np.any(counts > 2):
        raise ValueError('Volume mesh has nonmanifold tetrahedral faces')
    faces = faces[indices[counts == 1]]
    boundary = np.unique(faces)
    if not np.isin(landmarks, boundary).all():
        raise ValueError('Landmarks must be vertices on the volume boundary')
    return (vertices[boundary], np.searchsorted(boundary, faces),
            np.searchsorted(boundary, landmarks), boundary)


def incident_triangles(faces, landmark):
    return np.flatnonzero(np.any(faces == landmark, axis=1))


def shortest_landmark_edges(vertices, faces, landmarks):
    lengths = []
    for landmark in landmarks:
        neighbors = np.unique(faces[incident_triangles(faces, landmark)])
        neighbors = neighbors[neighbors != landmark]
        lengths.append(np.linalg.norm(vertices[neighbors] - vertices[landmark], axis=1).min())
    return np.asarray(lengths)


def rotate_face(face, first):
    return np.roll(face, -np.flatnonzero(face == first)[0])


def ordered_fan(faces, landmark):
    """Use the original left/right one-ring traversal before refining a landmark."""
    incident = incident_triangles(faces, landmark)
    wedges = {i: rotate_face(faces[i], landmark) for i in incident}
    ordered = deque([incident[0]])
    pending = list(incident[1:])
    while pending:
        unplaced = []
        for i in pending:
            _, left, right = wedges[i]
            if wedges[ordered[0]][1] == right:
                ordered.appendleft(i)
            elif wedges[ordered[-1]][2] == left:
                ordered.append(i)
            else:
                unplaced.append(i)
        if len(unplaced) == len(pending):
            raise ValueError('Landmark one-ring is not consistently oriented and connected')
        pending = unplaced
    return ordered


def refine_wedge(vertices, faces, index, center, radius, subdivisions):
    _, first, last = rotate_face(faces[index], center)
    adjacent = np.flatnonzero(np.any(faces == first, axis=1) & np.any(faces == last, axis=1))
    neighbors = adjacent[adjacent != index]
    if len(neighbors) != 1:
        raise ValueError('Landmark refinement requires a closed manifold surface')
    neighbor = neighbors[0]
    outside = next(i for i in faces[neighbor] if i != first and i != last)

    origin = vertices[center]
    edge1, edge2 = vertices[[first, last]] - origin
    axis1 = edge1 / np.linalg.norm(edge1)
    along = edge2 @ axis1
    across = edge2 - along * axis1
    width = np.linalg.norm(across)
    axis2 = across / width
    angle = np.arctan2(width, along)
    angles = np.linspace(0, angle, subdivisions + 1)
    cosine, sine = np.cos(angles), np.sin(angles)
    rays = cosine[:, None] * axis1 + sine[:, None] * axis2
    circle = origin + radius * rays
    length = np.linalg.norm(edge1)
    outer_radii = length / (cosine[1:-1] - (along - length) * sine[1:-1] / width)
    outer = origin + outer_radii[:, None] * rays[1:-1]

    circle_ids = np.empty(len(circle), dtype=np.int64)
    new = np.ones(len(circle), dtype=bool)
    for i in (0, len(circle) - 1):
        distance = np.linalg.norm(vertices - circle[i], axis=1)
        nearest = distance.argmin()
        if distance[nearest] < radius / 1000:
            circle_ids[i] = nearest
            new[i] = False
    n = len(vertices)
    circle_ids[new] = n + np.arange(new.sum())
    outer_ids = np.r_[first, n + new.sum() + np.arange(len(outer)), last]
    vertices = np.concatenate((vertices, circle[new], outer))

    inner = np.column_stack((np.full(subdivisions, center), circle_ids[:-1], circle_ids[1:]))
    strip = np.empty((2 * subdivisions, 3), dtype=np.int64)
    strip[::2] = np.column_stack((circle_ids[:-1], outer_ids[:-1], outer_ids[1:]))
    strip[1::2] = np.column_stack((circle_ids[1:], circle_ids[:-1], outer_ids[1:]))
    exterior = np.column_stack((outer_ids[:-1], np.full(subdivisions, outside), outer_ids[1:]))
    faces[index] = inner[0]
    faces[neighbor] = exterior[0]
    return vertices, np.concatenate((faces, inner[1:], strip, exterior[1:]))


def refine_landmarks(vertices, faces, landmarks, radii, subdivisions):
    faces = faces.copy()
    rings = []
    for landmark, radius in zip(landmarks, radii):
        for index in ordered_fan(faces, landmark):
            vertices, faces = refine_wedge(vertices, faces, index, landmark, radius, subdivisions)
        ring = np.unique(faces[incident_triangles(faces, landmark)])
        rings.append(ring[ring != landmark])
    return vertices, faces, rings


def cotangent_operators(vertices, faces):
    """Assemble positive cotangent stiffness and mixed Voronoi lumped areas."""
    triangle = vertices[faces]
    edge = np.roll(triangle, -1, axis=1) - triangle
    twice_area = np.linalg.norm(np.cross(edge[:, 0], edge[:, 1]), axis=1)
    if np.any(twice_area <= 0):
        raise ValueError('Landmark refinement produced a zero-area triangle')
    weights = -np.sum(edge * np.roll(edge, 1, axis=1), axis=2) / (2 * twice_area[:, None])
    first = np.roll(faces, -1, axis=1).ravel()
    second = np.roll(faces, -2, axis=1).ravel()
    w = weights.ravel()
    stiffness = coo_matrix((np.r_[-w, -w, w, w],
                            (np.r_[first, second, first, second], np.r_[second, first, first, second])),
                           shape=(len(vertices), len(vertices))).tocsr()
    opposite_length_sq = np.roll(np.sum(edge**2, axis=2), -1, axis=1)
    weighted_squared_length = opposite_length_sq * weights
    areas = (np.roll(weighted_squared_length, 1, axis=1)
             + np.roll(weighted_squared_length, -1, axis=1)) / 4
    obtuse_faces, obtuse_corners = np.where(weights < 0)
    areas[obtuse_faces] = twice_area[obtuse_faces, None] / 8
    areas[obtuse_faces, obtuse_corners] = twice_area[obtuse_faces] / 4
    mass = np.bincount(faces.ravel(), weights=areas.ravel(), minlength=len(vertices))
    return stiffness, mass


def circle_mass(vertices, cut_faces):
    edges = np.stack((cut_faces, np.roll(cut_faces, -1, axis=1)), axis=2).reshape(-1, 2)
    edges, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    boundary = edges[counts == 1]
    lengths = np.linalg.norm(vertices[boundary[:, 0]] - vertices[boundary[:, 1]], axis=1)
    return np.bincount(boundary.ravel(), weights=np.repeat(lengths / 2, 2), minlength=len(vertices))
