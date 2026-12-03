"""Independent rational checks for periodic full-plane wall families.

Run with: python3 verify.py
All assertions are exact; the file contains no third-party imports.
"""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd, prod

AXES = range(3)
INDICES = tuple(product(AXES, repeat=4))
CUBIC = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
DIAGONALS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def target(indices):
    i, j, k, l = indices
    return F((i == j) * (k == l) + (i == k) * (j == l) + (i == l) * (j == k), 15)


def moment(directions, weights):
    return {
        indices: sum(w * F(prod(v[i] for i in indices), dot(v, v) ** 2)
                     for v, w in zip(directions, weights))
        for indices in INDICES
    }


def determinant(rows):
    a, b, c = rows
    return (a[0] * (b[1]*c[2] - b[2]*c[1])
            + a[1] * (b[2]*c[0] - b[0]*c[2])
            + a[2] * (b[0]*c[1] - b[1]*c[0]))


def check_chamber():
    # For normals d, the complete families are d.x = k for every k in Z.
    # A point off all walls identifies one connected chamber by its strip indices.
    normals = CUBIC + DIAGONALS
    sample = (F(1, 3), F(1, 15), F(1, 15))
    lower = [dot(n, sample).__floor__() for n in normals]
    assert all(a < dot(n, sample) < a+1 for n, a in zip(normals, lower))
    planes = [(n, a + offset) for n, a in zip(normals, lower) for offset in (0, 1)]
    vertices = set()
    for triple in combinations(planes, 3):
        rows, rhs = zip(*triple)
        d = determinant(rows)
        if not d:
            continue
        # Cramer's rule.
        point = tuple(F(determinant([[s if j == i else row[j] for j in AXES]
                                     for row, s in zip(rows, rhs)]), d) for i in AXES)
        if all(a <= dot(n, point) <= a+1 for n, a in zip(normals, lower)):
            vertices.add(point)
    expected = {(0, 0, 0), (1, 0, 0), (F(1, 2), F(1, 2), 0), (F(1, 2), 0, F(1, 2))}
    assert vertices == expected
    return vertices


def six_normals(p, q):
    return [(0, q, p), (0, q, -p), (p, 0, q), (-p, 0, q), (q, p, 0), (q, -p, 0)]


def six_error(p, q):
    """Exact Frobenius-induced operator norm of M4 minus its isotropic target."""
    return abs(F(p**4 - 3*p*p*q*q + q**4, 5*(p*p + q*q)**2))


def fib_pairs(last_index):
    q, p = 1, 1
    for n in range(1, last_index+1):
        yield n, p, q   # F_(n+1) / F_n
        q, p = p, p+q


def check_six(p, q):
    dirs = six_normals(p, q)
    assert all(gcd(*v) == 1 for v in dirs)
    four = moment(dirs, [F(1, 6)] * 6)
    delta = four[0, 0, 1, 1] - F(1, 15)
    assert delta == -F((p*p-p*q-q*q)*(p*p+p*q-q*q), 15*(p*p+q*q)**2)
    residual = {ijkl: value - target(ijkl) for ijkl, value in four.items()}
    # Six independent symmetric strains span Sym(3). For each we compute the
    # actual residual-tensor action in raw 3x3 coordinates by contraction.
    modes = [([1, 1, 1], 0), ([1, -1, 0], -3*delta), ([0, 1, -1], -3*delta)]
    tests = [([[v[i] if i == j else 0 for j in AXES] for i in AXES], ev)
             for v, ev in modes]
    for a, b in combinations(AXES, 2):
        shear = [[int((i, j) in ((a, b), (b, a))) for j in AXES] for i in AXES]
        tests.append((shear, 2*delta))
    for strain, eigenvalue in tests:
        for i, j in product(AXES, repeat=2):
            result = sum(residual[i, j, k, l] * strain[k][l] for k, l in product(AXES, repeat=2))
            assert result == eigenvalue * strain[i][j]
    assert 3*abs(delta) == six_error(p, q)
    return 3*abs(delta)


# Exact arithmetic in Z[phi], represented by (a,b) for a+b*phi, phi^2=1+phi.
def add(u, v):
    return u[0]+v[0], u[1]+v[1]


def neg(u):
    return -u[0], -u[1]


def mul(u, v):
    a, b = u
    c, d = v
    return a*c+b*d, a*d+b*c+b*d


def phi_dot(u, v):
    return add(add(mul(u[0], v[0]), mul(u[1], v[1])), mul(u[2], v[2]))


def bracket(x, y, z):
    # Triple determinants with the first (projecting) axis represent 2D
    # area brackets on the quotient by that axis, up to one common factor.
    out = (0, 0)
    for i, j, k in permutations(AXES):
        t = mul(x[i], mul(y[j], z[k]))
        out = add(out, t if (j-i) % 3 == 1 else neg(t))
    return out


def check_icosahedron():
    one, zero, phi = (1, 0), (0, 0), (0, 1)
    dirs = [(zero, one, phi), (zero, one, neg(phi)), (phi, zero, one),
            (neg(phi), zero, one), (one, phi, zero), (one, neg(phi), zero)]
    squared_length = (2, 1)
    assert all(phi_dot(v, v) == squared_length for v in dirs)
    assert all(phi_dot(v, w) in (phi, neg(phi)) for v, w in combinations(dirs, 2))
    assert mul((5, 0), mul(phi, phi)) == mul(squared_length, squared_length)
    anchor = dirs[0]
    upper = [v if phi_dot(anchor, v) == phi else tuple(neg(e) for e in v)
             for v in dirs[1:]]
    # Consecutive projections on anchor-perp have positive 72-degree separation.
    cycle = next(c for c in permutations(upper) if all(phi_dot(c[i], c[(i+1)%5]) == phi
                                                       for i in range(5)))
    v0, v1, v2, v3 = cycle[:4]
    num = mul(bracket(anchor, v0, v2), bracket(anchor, v1, v3))
    den = mul(bracket(anchor, v0, v1), bracket(anchor, v2, v3))
    assert den != zero and num == mul((2, -1), den)  # (3-sqrt(5))/2


def check_height_cutoffs(limit):
    """Compare the predicted unique optimum against every reduced candidate."""
    previous = (1, 1)
    successor = (2, 1)
    best_pair, best_error = None, None
    count = 0
    for height in range(1, limit + 1):
        for q in range(1, height + 1):
            if gcd(height, q) != 1:
                continue
            count += 1
            candidate = six_error(height, q)
            if best_error is None or candidate < best_error:
                best_pair, best_error, ties = (height, q), candidate, 1
            elif candidate == best_error:
                ties += 1
        if height == successor[0]:
            previous = successor
            p, q = successor
            successor = (p + q, p)
        assert best_pair == previous and ties == 1, (height, best_pair, previous)
    return count


def main():
    if not __debug__:
        raise SystemExit("Run without -O; the verifier uses assertions.")
    weights = [F(2, 15)]*3 + [F(3, 20)]*4
    assert sum(weights) == 1
    exact = moment(CUBIC + DIAGONALS, weights)
    assert all(exact[idx] == target(idx) for idx in INDICES)
    for i, j in product(AXES, repeat=2):
        second = sum(w*F(n[i]*n[j], dot(n, n)) for w, n in zip(weights, CUBIC+DIAGONALS))
        assert second == F(i == j, 3)
    check_chamber()
    check_icosahedron()
    for n, p, q in fib_pairs(22):
        assert abs(p*p-p*q-q*q) == 1
        assert check_six(p, q) != 0
    count = check_height_cutoffs(512)
    assert count == 79852
    assert six_error(13, 8) == F(209, 271445)
    print("Passed: 9 second and 81 fourth moments for seven families; exact chamber vertices.")
    print("Passed: irrational icosahedral cross-ratio in Z[phi].")
    print("Passed: full matrix actions for 22 consecutive Fibonacci ratios.")
    print(f"Passed: every height cutoff 1 through 512, with {count:,} reduced pairs.")
    print("13:8 fourth-moment operator error = 209/271445.")


if __name__ == "__main__":
    main()
