#!/usr/bin/env python3
"""Independent exact-rational audit of the four-weight collision geometry.

Requirements: Python 3 only (standard library).
Run:        python four_weight_geometry_audit_pure_python.py

The script does not use SageMath or read the earlier JSON classification.
It constructs the 25 collision hyperplanes directly from pairs of the 16
subsets, subdivides the positive-weight simplex one hyperplane at a time,
and reconstructs the collision partitions and entropy profiles in every
retained cell.  All geometric calculations use fractions.Fraction.

The finite-cell argument used by the splitter is:
  * Cutting a bounded polytope by a hyperplane creates new vertices only at
    old vertices or at intersections of the cutting hyperplane with old
    edges.  We test all pairs of old vertices, so all edge intersections are
    included; extra chord intersections are feasible points and are removed
    unless they satisfy the exact active-normal vertex criterion.
  * A feasible point is a vertex exactly when the normals of its active
    equalities and inequalities span Q^3.
  * A clipped arrangement face meets the open simplex in its relative
    interior exactly when its clipped polytope has the same dimension as the
    arrangement face and the average of its vertices has four positive
    barycentric coordinates.

This provides a second implementation of the classification, independent
of SageMath's HyperplaneArrangements.closed_faces() routine.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from time import perf_counter

ZERO = F(0)
ONE = F(1)

EXPECTED_HYPERPLANES = 25
EXPECTED_CELLS = 1519
EXPECTED_DIMENSIONS = {0: 75, 1: 424, 2: 684, 3: 336}
EXPECTED_RAW_CLASSES = 23
EXPECTED_PROFILES = 23

REPRESENTATIVES = [
    (1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 1, 3),
    (1, 1, 2, 2), (1, 1, 1, 4), (1, 1, 2, 3),
    (1, 1, 2, 4), (1, 1, 3, 3), (1, 2, 2, 3),
    (1, 1, 2, 5), (1, 1, 3, 4), (1, 2, 3, 3),
    (1, 1, 3, 5), (1, 2, 3, 4), (1, 1, 3, 6),
    (1, 2, 3, 5), (1, 2, 3, 6), (1, 2, 4, 5),
    (1, 3, 3, 5), (1, 2, 3, 7), (1, 2, 4, 7),
    (1, 2, 4, 8), (1, 3, 5, 7),
]


def evaluate(affine_row, point):
    """Evaluate a*x + b*y + c*z + d exactly."""
    a, b, c, d = affine_row
    x, y, z = point
    return a * x + b * y + c * z + d


def row_rank(rows):
    """Exact rank over Q for row vectors with at most three entries."""
    pivots = {}
    for vector in rows:
        row = [F(value) for value in vector]
        for pivot in sorted(pivots):
            if row[pivot]:
                multiplier = row[pivot]
                row = [x - multiplier * y
                       for x, y in zip(row, pivots[pivot])]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is None:
            continue
        divisor = row[pivot]
        row = [value / divisor for value in row]
        for old_pivot, old_row in list(pivots.items()):
            if old_row[pivot]:
                multiplier = old_row[pivot]
                pivots[old_pivot] = [x - multiplier * y
                                     for x, y in zip(old_row, row)]
        pivots[pivot] = row
    return len(pivots)


def active_normal_rank(point, inequalities, equalities):
    """Rank of normals of all constraints active at a feasible point."""
    normals = [row[:3] for row in equalities]
    normals.extend(row[:3] for row in inequalities
                   if evaluate(row, point) == 0)
    return row_rank(normals)


def vertices_after_cut(parent_vertices, hyperplane, inequalities,
                       equalities, child_sign):
    """Return the exact vertices of one child after cutting by a hyperplane.

    child_sign is +1, -1, or 0, corresponding to h>=0, h<=0, or h=0.
    Every new child vertex is either an old vertex or an intersection of h=0
    with an old edge.  Pairing all old vertices includes every such edge
    intersection.  Non-edge chords produce feasible points too, but the
    active-normal test below discards them unless they really are vertices.
    """
    values = [evaluate(hyperplane, vertex) for vertex in parent_vertices]
    candidates = [vertex for vertex, value in zip(parent_vertices, values)
                  if value == 0]

    for i, j in combinations(range(len(parent_vertices)), 2):
        value_i, value_j = values[i], values[j]
        if value_i * value_j < 0:
            # Exact affine interpolation parameter giving h(point)=0.
            t = value_i / (value_i - value_j)
            vertex_i, vertex_j = parent_vertices[i], parent_vertices[j]
            point = tuple(vertex_i[d] + t * (vertex_j[d] - vertex_i[d])
                          for d in range(3))
            candidates.append(point)

    if child_sign > 0:
        candidates.extend(vertex for vertex, value in zip(parent_vertices, values)
                          if value > 0)
        child_inequalities = inequalities + (hyperplane,)
        child_equalities = equalities
    elif child_sign < 0:
        candidates.extend(vertex for vertex, value in zip(parent_vertices, values)
                          if value < 0)
        child_inequalities = inequalities + (
            tuple(-value for value in hyperplane),
        )
        child_equalities = equalities
    else:
        child_inequalities = inequalities
        child_equalities = equalities + (hyperplane,)

    vertices = set()
    for point in candidates:
        if not all(evaluate(row, point) == 0 for row in child_equalities):
            continue
        if not all(evaluate(row, point) >= 0 for row in child_inequalities):
            continue
        if active_normal_rank(point, child_inequalities,
                              child_equalities) == 3:
            vertices.add(point)

    return tuple(sorted(vertices)), child_inequalities, child_equalities


def collision_hyperplanes():
    """Generate the 25 subset-sum collision planes from all mask pairs."""
    collision_normals = set()
    for left, right in product(range(16), repeat=2):
        if left == right:
            continue
        normal = tuple(((left >> i) & 1) - ((right >> i) & 1)
                       for i in range(4))
        # Same-sign-only normals cannot vanish for strictly positive weights.
        if 1 in normal and -1 in normal:
            first_nonzero = next(value for value in normal if value)
            if first_nonzero < 0:
                normal = tuple(-value for value in normal)
            collision_normals.add(normal)

    # Substitute w4=1-x-y-z in c.w=0.
    affine_planes = tuple(
        (F(c[0] - c[3]), F(c[1] - c[3]),
         F(c[2] - c[3]), F(c[3]))
        for c in sorted(collision_normals)
    )
    assert len(collision_normals) == EXPECTED_HYPERPLANES
    assert len(set(affine_planes)) == EXPECTED_HYPERPLANES
    return affine_planes


def affine_dimension(points):
    if len(points) <= 1:
        return 0
    origin = points[0]
    difference_vectors = [
        tuple(point[i] - origin[i] for i in range(3))
        for point in points[1:]
    ]
    return row_rank(difference_vectors)


def clipped_face_meets_open_simplex(vertices, equalities):
    """Exact clipping-lemma test for one arrangement face."""
    if not vertices:
        return False

    face_dimension = 3 - row_rank([row[:3] for row in equalities])
    if affine_dimension(vertices) != face_dimension:
        return False

    # The average of all vertices lies in the relative interior of a bounded
    # polytope.  Strictly positive barycentric coordinates mean it lies in
    # the interior of the weight simplex.
    count = F(len(vertices))
    center = tuple(sum(vertex[i] for vertex in vertices) / count
                   for i in range(3))
    weights = (center[0], center[1], center[2], ONE - sum(center))
    return all(weight > 0 for weight in weights)


def subset_sum_partition_and_profile(weights):
    """Return the raw mask partition and its five-count entropy profile."""
    groups = defaultdict(list)
    for mask in range(16):
        subset_sum = sum(
            (weights[i] for i in range(4) if (mask >> i) & 1), ZERO
        )
        groups[subset_sum].append(mask)

    raw_partition = tuple(sorted(
        tuple(sorted(masks)) for masks in groups.values()
    ))
    profile = tuple(sorted(
        tuple(sum(1 for mask in masks if mask.bit_count() == k)
              for k in range(5))
        for masks in groups.values()
    ))
    return raw_partition, profile


def relabel_mask(mask, permutation):
    result = 0
    for old_index in range(4):
        if (mask >> old_index) & 1:
            result |= 1 << permutation[old_index]
    return result


def canonical_partition(raw_partition):
    """Canonicalize a mask partition under all 24 weight relabellings."""
    best = None
    for permutation in permutations(range(4)):
        relabelled = tuple(sorted(
            tuple(sorted(relabel_mask(mask, permutation) for mask in group))
            for group in raw_partition
        ))
        if best is None or relabelled < best:
            best = relabelled
    return best


def main():
    start = perf_counter()

    # The closed positive-weight simplex x,y,z>=0 and x+y+z<=1.
    simplex_inequalities = (
        (ONE, ZERO, ZERO, ZERO),
        (ZERO, ONE, ZERO, ZERO),
        (ZERO, ZERO, ONE, ZERO),
        (-ONE, -ONE, -ONE, ONE),
    )
    simplex_vertices = (
        (ZERO, ZERO, ZERO),
        (ZERO, ZERO, ONE),
        (ZERO, ONE, ZERO),
        (ONE, ZERO, ZERO),
    )

    # A cell is (inequalities, equalities, sign_vector, vertices).
    cells = [(simplex_inequalities, (), (), simplex_vertices)]
    hyperplanes = collision_hyperplanes()

    for plane_number, hyperplane in enumerate(hyperplanes, start=1):
        next_cells = []
        for inequalities, equalities, signs, vertices in cells:
            values = [evaluate(hyperplane, vertex) for vertex in vertices]
            has_positive = any(value > 0 for value in values)
            has_negative = any(value < 0 for value in values)

            if has_positive and has_negative:
                # The new hyperplane crosses the relative interior of this
                # cell: retain its positive, negative, and zero faces.
                for sign in (1, -1, 0):
                    new_vertices, new_inequalities, new_equalities = (
                        vertices_after_cut(
                            vertices, hyperplane, inequalities,
                            equalities, sign
                        )
                    )
                    if clipped_face_meets_open_simplex(
                        new_vertices, new_equalities
                    ):
                        next_cells.append((
                            new_inequalities, new_equalities,
                            signs + (sign,), new_vertices
                        ))
            else:
                # The whole relative interior is on one side, or the
                # hyperplane contains the entire cell.
                sign = 1 if has_positive else (-1 if has_negative else 0)
                if sign == 0:
                    new_inequalities = inequalities
                    new_equalities = equalities + (hyperplane,)
                elif sign > 0:
                    new_inequalities = inequalities + (hyperplane,)
                    new_equalities = equalities
                else:
                    new_inequalities = inequalities + (
                        tuple(-value for value in hyperplane),
                    )
                    new_equalities = equalities

                if clipped_face_meets_open_simplex(vertices, new_equalities):
                    next_cells.append((
                        new_inequalities, new_equalities,
                        signs + (sign,), vertices
                    ))

        cells = next_cells

    # Each final sign vector represents one arrangement face meeting the
    # open simplex.  Reconstruct all profiles from rational interior points.
    sign_vectors = [cell[2] for cell in cells]
    assert len(set(sign_vectors)) == len(sign_vectors)

    dimensions = Counter(
        3 - row_rank([row[:3] for row in equalities])
        for _, equalities, _, _ in cells
    )
    raw_classes = set()
    profiles = set()

    for inequalities, equalities, signs, vertices in cells:
        count = F(len(vertices))
        center = tuple(sum(vertex[i] for vertex in vertices) / count
                       for i in range(3))
        weights = (center[0], center[1], center[2], ONE - sum(center))
        assert all(weight > 0 for weight in weights)
        assert sum(weights) == 1

        observed_signs = tuple(
            1 if evaluate(plane, center) > 0 else
            -1 if evaluate(plane, center) < 0 else 0
            for plane in hyperplanes
        )
        assert observed_signs == signs

        raw, profile = subset_sum_partition_and_profile(weights)
        raw_classes.add(canonical_partition(raw))
        profiles.add(profile)

    representative_raw_classes = set()
    representative_profiles = set()
    for representative in REPRESENTATIVES:
        raw, profile = subset_sum_partition_and_profile(
            tuple(F(value) for value in representative)
        )
        representative_raw_classes.add(canonical_partition(raw))
        representative_profiles.add(profile)

    # Final reproducibility assertions.
    assert len(cells) == EXPECTED_CELLS
    assert dict(dimensions) == EXPECTED_DIMENSIONS
    assert len(raw_classes) == EXPECTED_RAW_CLASSES
    assert len(profiles) == EXPECTED_PROFILES
    assert raw_classes == representative_raw_classes
    assert profiles == representative_profiles

    print("FOUR-WEIGHT PURE-PYTHON EXACT GEOMETRY AUDIT")
    print("Arithmetic: exact fractions only")
    print("Collision hyperplanes:", len(hyperplanes))
    print("Retained arrangement cells:", len(cells))
    print("Retained face dimensions:", dict(sorted(dimensions.items())))
    print("Unique sign vectors:", len(set(sign_vectors)))
    print("Permutation-canonical raw partition classes:", len(raw_classes))
    print("Entropy profiles:", len(profiles))
    print("Representative raw-class set matches:",
          raw_classes == representative_raw_classes)
    print("Representative profile set matches:",
          profiles == representative_profiles)
    print("ALL EXACT GEOMETRY CHECKS PASSED")
    print("Elapsed seconds:", round(perf_counter() - start, 3))


if __name__ == "__main__":
    main()
