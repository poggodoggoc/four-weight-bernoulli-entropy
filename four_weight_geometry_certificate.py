#!/usr/bin/env sage -python
"""Independent exact reproducibility certificate for the four-weight case.

Run with:
    sage -python four_weight_geometry_certificate.py
or inside a Sage-enabled Python environment:
    python four_weight_geometry_certificate.py

This script independently reconstructs the collision arrangement from all
pairs of the 16 subset masks, enumerates Sage's exact closed faces, clips
those faces against the positive-weight simplex, and reconstructs every
retained subset-sum partition/profile.  It does not read the large JSON file.
"""

from sage.all import *
from sage.env import SAGE_VERSION
from itertools import product, permutations
from collections import Counter

EXPECTED_FACE_COUNT = 5299
EXPECTED_RETAINED_FACE_COUNT = 1519
EXPECTED_DIMENSION_COUNTS = {0: 75, 1: 424, 2: 684, 3: 336}
EXPECTED_RAW_CLASSES = 23
EXPECTED_PROFILES = 23

KNOWN_REPRESENTATIVES = [
    (1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 1, 3),
    (1, 1, 2, 2), (1, 1, 1, 4), (1, 1, 2, 3),
    (1, 1, 2, 4), (1, 1, 3, 3), (1, 2, 2, 3),
    (1, 1, 2, 5), (1, 1, 3, 4), (1, 2, 3, 3),
    (1, 1, 3, 5), (1, 2, 3, 4), (1, 1, 3, 6),
    (1, 2, 3, 5), (1, 2, 3, 6), (1, 2, 4, 5),
    (1, 3, 3, 5), (1, 2, 3, 7), (1, 2, 4, 7),
    (1, 2, 4, 8), (1, 3, 5, 7),
]


def canonical_sign_vector(c):
    c = tuple(ZZ(x) for x in c)
    first = next(x for x in c if x != 0)
    return tuple(-x for x in c) if first < 0 else c


def collision_vectors_from_subset_pairs():
    """Generate collision normals independently from all 16x16 mask pairs."""
    result = set()
    for left, right in product(range(16), repeat=2):
        if left == right:
            continue
        c = tuple(
            ((left >> i) & 1) - ((right >> i) & 1)
            for i in range(4)
        )
        if 1 in c and -1 in c:
            result.add(canonical_sign_vector(c))
    return tuple(sorted(result))


def canonical_equation(row):
    row = tuple(QQ(x) for x in row)
    first = next(x for x in row if x != 0)
    return tuple(x / first for x in row)


def make_arrangement(vectors):
    H = HyperplaneArrangements(QQ, names=("x", "y", "z"))
    V = H.ambient_space()
    planes = []
    for c in vectors:
        normal = (c[0] - c[3], c[1] - c[3], c[2] - c[3])
        planes.append(V(normal, c[3]))
    A = H(*planes)

    expected_rows = {
        canonical_equation((c[0] - c[3], c[1] - c[3], c[2] - c[3], c[3]))
        for c in vectors
    }
    actual_rows = {
        canonical_equation(tuple(h.normal()) + (h.constant_term(),))
        for h in A.hyperplanes()
    }
    assert len(expected_rows) == 25
    assert len(actual_rows) == 25
    assert actual_rows == expected_rows
    return A


def closed_weight_simplex():
    return Polyhedron(
        ieqs=[
            [0, 1, 0, 0],
            [0, 0, 1, 0],
            [0, 0, 0, 1],
            [1, -1, -1, -1],
        ],
        base_ring=QQ,
    )


def candidate_for_face(sign_vector, face, simplex, arrangement):
    clipped = face.intersection(simplex)
    if clipped.is_empty() or clipped.dim() != face.dim():
        return None

    vertices = clipped.vertices_list()
    if not vertices:
        raise AssertionError("A nonempty bounded polytope had no vertices")

    m = QQ(len(vertices))
    point = tuple(sum(QQ(v[i]) for v in vertices) / m for i in range(3))
    weights = (point[0], point[1], point[2], QQ(1) - sum(point))

    if not all(w > 0 for w in weights):
        return None

    observed = tuple(int(s) for s in arrangement.sign_vector(point))
    expected = tuple(int(s) for s in sign_vector)
    assert observed == expected
    assert sum(weights) == 1
    return weights


def subset_size(mask):
    return mask.bit_count()


def collision_data(weights):
    groups = {}
    for mask in range(16):
        total = QQ(0)
        for i in range(4):
            if mask & (1 << i):
                total += weights[i]
        groups.setdefault(total, []).append(mask)

    raw = tuple(sorted(tuple(sorted(g)) for g in groups.values()))
    profile = []
    for masks in groups.values():
        profile.append(tuple(
            sum(1 for mask in masks if subset_size(mask) == k)
            for k in range(5)
        ))
    return raw, tuple(sorted(profile))


def relabel_mask(mask, permutation):
    result = 0
    for old in range(4):
        if mask & (1 << old):
            result |= 1 << permutation[old]
    return result


def canonical_partition(raw):
    best = None
    for perm in permutations(range(4)):
        mapped = tuple(sorted(
            tuple(sorted(relabel_mask(mask, perm) for mask in group))
            for group in raw
        ))
        if best is None or mapped < best:
            best = mapped
    return best


def main():
    vectors = collision_vectors_from_subset_pairs()
    assert len(vectors) == 25
    A = make_arrangement(vectors)
    simplex = closed_weight_simplex()
    assert simplex.dim() == 3

    # Directly verify the affine substitution against original 4D equations.
    substitution_checks = 0
    samples = [
        tuple(QQ(x) / 15 for x in (1, 2, 4, 8)),
        tuple(QQ(x) / 8 for x in (1, 1, 2, 4)),
        tuple(QQ(x) / 7 for x in (1, 1, 2, 3)),
    ]
    for w in samples:
        x, y, z = w[:3]
        assert sum(w) == 1 and all(t > 0 for t in w)
        for c in vectors:
            original = sum(c[i] * w[i] for i in range(4))
            affine = ((c[0]-c[3])*x + (c[1]-c[3])*y
                      + (c[2]-c[3])*z + c[3])
            assert original == affine
            substitution_checks += 1
    assert substitution_checks == 75

    # Sage's method is exhaustive for the full arrangement; see its documented
    # face/sign-vector bijection and its incremental exact subdivision loop.
    faces = A.closed_faces(labelled=True)
    all_dimension_counts = Counter()
    retained_dimension_counts = Counter()
    retained_sign_vectors = set()
    raw_classes = set()
    profiles = set()
    retained = 0

    for sign_vector, face in faces:
        all_dimension_counts[face.dim()] += 1
        weights = candidate_for_face(sign_vector, face, simplex, A)
        if weights is None:
            continue
        retained += 1
        retained_dimension_counts[face.dim()] += 1
        sign_key = tuple(int(s) for s in sign_vector)
        assert sign_key not in retained_sign_vectors
        retained_sign_vectors.add(sign_key)
        raw, profile = collision_data(weights)
        raw_classes.add(canonical_partition(raw))
        profiles.add(profile)

    known_raw_classes = set()
    known_profiles = set()
    for representative in KNOWN_REPRESENTATIVES:
        known_raw, known_profile = collision_data(
            tuple(QQ(x) for x in representative)
        )
        known_raw_classes.add(canonical_partition(known_raw))
        known_profiles.add(known_profile)

    assert len(known_raw_classes) == EXPECTED_RAW_CLASSES
    assert len(known_profiles) == EXPECTED_PROFILES
    assert known_raw_classes == raw_classes

    assert len(faces) == EXPECTED_FACE_COUNT
    assert retained == EXPECTED_RETAINED_FACE_COUNT
    assert dict(retained_dimension_counts) == EXPECTED_DIMENSION_COUNTS
    assert len(retained_sign_vectors) == retained
    assert len(raw_classes) == EXPECTED_RAW_CLASSES
    assert len(profiles) == EXPECTED_PROFILES
    assert known_profiles == profiles

    print("FOUR-WEIGHT EXACT GEOMETRY CERTIFICATE")
    print("Sage version:", SAGE_VERSION)
    print("Collision normals generated from subset pairs:", len(vectors))
    print("Actual Sage hyperplanes:", len(A.hyperplanes()))
    print("Exact hyperplane equation-set match:", True)
    print("Affine substitution checks:", substitution_checks)
    print("Closed arrangement faces:", len(faces))
    print("All arrangement-face dimensions:", dict(sorted(all_dimension_counts.items())))
    print("Retained-face dimension counts:", dict(sorted(retained_dimension_counts.items())))
    print("Retained positive-simplex faces:", retained)
    print("Retained sign vectors are unique:", len(retained_sign_vectors) == retained)
    print("Canonical raw partition classes:", len(raw_classes))
    print("Entropy profiles:", len(profiles))
    print("Known representatives reproduce all raw classes:", known_raw_classes == raw_classes)
    print("Known representatives reproduce complete profile set:", known_profiles == profiles)
    print("ALL GEOMETRY CERTIFICATE CHECKS PASSED")


if __name__ == "__main__":
    main()
