"""Landmark-Adapted FMaps by Panine, Kirgo and Ovsjanikov."""

import argparse
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.io import loadmat, savemat
from scipy.linalg import eigh
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh, splu
from scipy.spatial import cKDTree

from laf_geometry import (circle_mass, cotangent_operators, refine_landmarks,
                          shortest_landmark_edges, volume_boundary)


STEKLOV_MODES = 10
CIRCLE_SUBDIVISIONS = 10
CIRCLE_SHIFTS = 200
LB_MODES = 120
LB_START = 20
LB_STEP = 5


@dataclass(frozen=True)
class Ring:
    vertices: np.ndarray
    mass: np.ndarray
    eigenvalues: np.ndarray
    normal_derivatives: np.ndarray


@dataclass(frozen=True)
class Spectrum:
    basis: np.ndarray
    stiffness: csr_matrix
    rings: list[Ring]
    interior: np.ndarray


def dirichlet_lb(stiffness, mass):
    """Dirichlet Laplace–Beltrami basis, normalized in the stiffness product."""
    scale = 1 / np.sqrt(mass)
    inv_root = diags(scale)
    matrix = inv_root @ stiffness @ inv_root
    count = LB_MODES + 10
    if len(mass) <= count:
        values, vectors = eigh(matrix.toarray())
    else:
        values, vectors = eigsh(matrix, k=count, sigma=1e-6, which='LM')
    order = np.argsort(values)
    order = order[values[order] >= 1e-4][:LB_MODES]
    return scale[:, None] * vectors[:, order] / np.sqrt(values[order])


def compute_spectrum(vertices, faces, landmarks, radii):
    vertices, faces, rings = refine_landmarks(vertices, faces, landmarks, radii, CIRCLE_SUBDIVISIONS)
    _, surface_mass = cotangent_operators(vertices, faces)
    kept = np.ones(len(vertices), dtype=bool)
    kept[landmarks] = False
    cut_faces = faces[kept[faces].all(axis=1)]
    edge_mass = circle_mass(vertices, cut_faces)[kept]
    segment_ids = np.cumsum(kept) - 1
    rings = [segment_ids[ring] for ring in rings]
    rim = np.concatenate(rings)
    if (len(np.unique(rim)) != len(rim) or np.any(edge_mass[rim] <= 0)
            or np.count_nonzero(edge_mass) != len(rim)):
        raise ValueError('Landmark circles overlap or leave an incomplete boundary')
    interior = np.flatnonzero(edge_mass == 0)
    stiffness, _ = cotangent_operators(vertices[kept], segment_ids[cut_faces])
    k_ii = stiffness[interior][:, interior].tocsc()
    solve = splu(k_ii).solve

    # Fit all Kronecker landmark harmonics with the same interior factorization.
    harmonics = np.zeros((len(edge_mass), len(rings)))
    for i, ring in enumerate(rings):
        harmonics[ring, i] = 1
    harmonics[interior] = solve(-(stiffness[interior][:, rim] @ harmonics[rim]))
    flux = stiffness @ harmonics

    steklov_basis = np.zeros((len(edge_mass), len(rings) * STEKLOV_MODES))
    ring_data = []
    for i, ring in enumerate(rings):
        # Eliminate the harmonic interior. Other circles have Dirichlet value zero.
        k_ib = stiffness[interior][:, ring]
        lift = solve(-k_ib.toarray())
        schur = stiffness[ring][:, ring].toarray() + k_ib.T @ lift
        mass = edge_mass[ring]
        values, trace = eigh((schur + schur.T) / 2, np.diag(mass),
                             subset_by_index=(0, STEKLOV_MODES - 1))
        if values[0] <= 0:
            raise ValueError('Dirichlet–Steklov modes require a positive boundary energy')
        boundary_basis = trace / np.sqrt(values)
        columns = slice(i * STEKLOV_MODES, (i + 1) * STEKLOV_MODES)
        steklov_basis[ring, columns] = boundary_basis
        steklov_basis[interior, columns] = lift @ boundary_basis
        derivatives = trace @ (boundary_basis.T @ (mass[:, None] * flux[ring]))
        ring_data.append(Ring(ring, mass, values, derivatives))

    mass = surface_mass[kept][interior] / surface_mass.sum()
    lb = dirichlet_lb(k_ii, mass)
    basis = np.zeros((len(edge_mass), steklov_basis.shape[1] + lb.shape[1]))
    basis[:, :steklov_basis.shape[1]] = steklov_basis
    basis[interior, steklov_basis.shape[1]:] = lb
    return Spectrum(basis, stiffness, ring_data, interior)


def initial_circle_maps(source, target):
    """Choose the best discrete rotation by matching landmark normal derivatives."""
    target_to_source = np.full(len(target.basis), -1, dtype=np.int64)
    source_to_target = np.full(len(source.basis), -1, dtype=np.int64)
    for i, (src, tgt) in enumerate(zip(source.rings, target.rings)):
        src_features = np.delete(src.normal_derivatives, i, axis=1)
        tgt_features = np.delete(tgt.normal_derivatives, i, axis=1)
        src_angles = np.arange(1, len(src.vertices) + 1) / len(src.vertices)
        tgt_angles = np.arange(1, len(tgt.vertices) + 1) / len(tgt.vertices)
        target_tree = cKDTree(tgt_angles[:, None])
        best_energy = np.inf
        for shift in np.arange(CIRCLE_SHIFTS) / CIRCLE_SHIFTS:
            rotated = (src_angles + shift) % 1
            ts = cKDTree(rotated[:, None]).query(tgt_angles[:, None])[1]
            st = target_tree.query(rotated[:, None])[1]
            target_error = (tgt_features - src_features[ts])**2
            source_error = (src_features - tgt_features[st])**2
            energy = tgt.mass @ target_error.sum(axis=1) + src.mass @ source_error.sum(axis=1)
            if energy < best_energy:
                best_energy = energy
                target_to_source[tgt.vertices] = src.vertices[ts]
                source_to_target[src.vertices] = tgt.vertices[st]
    return target_to_source, source_to_target


def restricted_functional_map(source, target, target_to_source, lb_count):
    steklov_count = len(target.rings) * STEKLOV_MODES
    rank = steklov_count + lb_count
    coefficients = np.zeros((rank, rank))
    for i, ring in enumerate(target.rings):
        columns = slice(i * STEKLOV_MODES, (i + 1) * STEKLOV_MODES)
        target_trace = target.basis[ring.vertices, columns]
        source_trace = source.basis[target_to_source[ring.vertices], columns]
        block = target_trace.T @ (ring.mass[:, None] * source_trace)
        coefficients[columns, columns] = ring.eigenvalues[:, None] * block
    if lb_count:
        columns = slice(steklov_count, rank)
        coefficients[columns, columns] = (target.basis[:, columns].T
            @ (target.stiffness @ source.basis[target_to_source, columns]))
    return coefficients


def embeddings(reference, query, forward, reverse):
    """Use the upstream fast embedding with unit properness, orthogonality and bijectivity weights."""
    rank = len(forward)
    identity = np.eye(rank)
    return (reference.basis[:, :rank] @ (identity + forward.T + reverse),
            query.basis[:, :rank] @ (2 * identity + forward))


def nearest(reference, query):
    """Exact Euclidean nearest neighbors in batches, using the same metric as ANN."""
    indices = np.empty(len(query), dtype=np.int64)
    norm_squared = np.einsum('ij,ij->i', reference, reference)
    batch_size = max(1, (1 << 20) // len(reference))
    for start in range(0, len(query), batch_size):
        block = query[start:start + batch_size]
        distances = norm_squared - 2 * (block @ reference.T)
        indices[start:start + len(block)] = np.argmin(distances, axis=1)
    return indices


def separate_nearest(reference, query, reference_embedding, query_embedding):
    point_map = np.empty(len(query_embedding), dtype=np.int64)
    subsets = [(reference.interior, query.interior)]
    subsets.extend((r.vertices, q.vertices) for r, q in zip(reference.rings, query.rings))
    for ref, qry in subsets:
        point_map[qry] = ref[nearest(reference_embedding[ref], query_embedding[qry])]
    return point_map


def zoomout(source, target, source_count, target_count):
    target_to_source, source_to_target = initial_circle_maps(source, target)
    src_fmap = restricted_functional_map(source, target, target_to_source, 0)
    tgt_fmap = restricted_functional_map(target, source, source_to_target, 0)
    src, tgt = embeddings(source, target, src_fmap, tgt_fmap)
    target_to_source = separate_nearest(source, target, src, tgt)
    tgt, src = embeddings(target, source, tgt_fmap, src_fmap)
    source_to_target = separate_nearest(target, source, tgt, src)

    max_lb = min(source.basis.shape[1], target.basis.shape[1]) - len(source.rings) * STEKLOV_MODES
    if max_lb <= 0:
        raise ValueError('No positive Dirichlet Laplace–Beltrami modes are available')
    schedule = [*range(LB_START, max_lb, LB_STEP), max_lb]
    for lb_count in schedule:
        src_fmap = restricted_functional_map(source, target, target_to_source, lb_count)
        tgt_fmap = restricted_functional_map(target, source, source_to_target, lb_count)
        src, tgt = embeddings(source, target, src_fmap, tgt_fmap)
        if lb_count == max_lb:
            target_to_source = nearest(src[:source_count], tgt[:target_count])
        else:
            target_to_source = nearest(src, tgt)
        tgt, src = embeddings(target, source, tgt_fmap, src_fmap)
        if lb_count == max_lb:
            source_to_target = nearest(tgt[:target_count], src[:source_count])
        else:
            source_to_target = nearest(tgt, src)
    return source_to_target, target_to_source


def match_surfaces(src_v, src_f, src_landmarks, tgt_v, tgt_f, tgt_landmarks):
    """Match closed, oriented triangle meshes and return both zero-based vertex maps."""
    src_v, tgt_v = np.asarray(src_v, dtype=float), np.asarray(tgt_v, dtype=float)
    src_f, tgt_f = np.asarray(src_f, dtype=np.intp), np.asarray(tgt_f, dtype=np.intp)
    src_landmarks = np.asarray(src_landmarks, dtype=np.intp).ravel()
    tgt_landmarks = np.asarray(tgt_landmarks, dtype=np.intp).ravel()
    n = len(src_landmarks)
    if (n < 2 or len(tgt_landmarks) != n or len(np.unique(src_landmarks)) != n
            or len(np.unique(tgt_landmarks)) != n):
        raise ValueError('At least two distinct paired surface landmarks are required')
    src_edges = shortest_landmark_edges(src_v, src_f, src_landmarks)
    tgt_edges = shortest_landmark_edges(tgt_v, tgt_f, tgt_landmarks)
    radii = 0.5 * np.minimum(src_edges, tgt_edges)
    source = compute_spectrum(src_v, src_f, src_landmarks, radii)
    target = compute_spectrum(tgt_v, tgt_f, tgt_landmarks, radii)
    src_free = np.setdiff1d(np.arange(len(src_v)), src_landmarks)
    tgt_free = np.setdiff1d(np.arange(len(tgt_v)), tgt_landmarks)
    st, ts = zoomout(source, target, len(src_free), len(tgt_free))
    forward, reverse = np.empty(len(src_v), dtype=np.int64), np.empty(len(tgt_v), dtype=np.int64)
    forward[src_free], forward[src_landmarks] = tgt_free[st], tgt_landmarks
    reverse[tgt_free], reverse[tgt_landmarks] = src_free[ts], src_landmarks
    return forward, reverse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='Prepared volume pair with one-based tet and landmark indices')
    parser.add_argument('output', type=Path, help='Estimated surface correspondence')
    args = parser.parse_args()
    start = perf_counter()
    data = loadmat(args.input, variable_names=['src_v', 'src_t', 'tgt_v', 'tgt_t', 'land_src', 'land_tgt'])
    source = volume_boundary(data['src_v'], data['src_t'] - 1, data['land_src'].ravel() - 1)
    target = volume_boundary(data['tgt_v'], data['tgt_t'] - 1, data['land_tgt'].ravel() - 1)
    print(f'Dirichlet-Steklov matching, {len(source[0])} source and {len(target[0])} target surface vertices',
          flush=True)
    forward, _ = match_surfaces(*source[:3], *target[:3])
    target_ids = target[3][forward]
    elapsed = perf_counter() - start
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix('.tmp')
    savemat(temporary, dict(boundary_v=data['tgt_v'][target_ids], source_boundary=source[3] + 1,
                            target_vertex_ids=target_ids + 1, surface_seconds=elapsed), appendmat=False)
    temporary.replace(args.output)
    print(f'surface_seconds {elapsed:.6f}, unique target vertices {len(np.unique(forward))}/{len(forward)}',
          flush=True)


if __name__ == '__main__':
    main()
