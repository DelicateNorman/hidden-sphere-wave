"""Exact horizontal framework, in coordinates (x, y/sqrt(2)).
z is the INVERSE character on the first horizontal period.
"""

import sympy as s

if not __debug__:
    raise RuntimeError("enable assertions")
g = s.sqrt(5)
d = (5 + 4 * g) / 22
f = (5 * g - 2) / 22
c = [0, 0, 1, 0, 0, 1, 1, 0, 1, 1]
H = s.Rational(1, 2)
ax, ay = 1 + 4 * d, (1 + g) / 2
X = [(H - d, H + f), (0, 0), (H, H), (1, 0), (H + d, H + f)]
X += [(x + ax / 2, H + 2 * f - y) for x, y in X]
E = [
    (0, 1, 0, 1),
    (0, 2, 0, 0),
    (0, 8, -1, 0),
    (0, 9, -1, 0),
    (1, 2, 0, 0),
    (1, 3, 0, 0),
    (1, 8, -1, -1),
    (1, 9, -1, 0),
    (2, 3, 0, 0),
    (2, 4, 0, 0),
    (3, 4, 0, -1),
    (3, 5, 0, 0),
    (3, 6, 0, -1),
    (4, 5, 0, 0),
    (4, 6, 0, 0),
    (5, 6, 0, -1),
    (5, 7, 0, 0),
    (6, 7, 0, 0),
    (6, 8, 0, 0),
    (7, 8, 0, 0),
    (7, 9, 0, 0),
    (8, 9, 0, 1),
]
z, w = s.symbols("z w")
mat = s.zeros(22, 20)
cell = s.zeros(22, 3)
for k, (i, j, n, m) in enumerate(E):
    x = s.expand(X[j][0] - X[i][0] + ax * n)
    y = s.expand(X[j][1] - X[i][1] + ay * m)
    assert s.expand(x * x + 2 * y * y + H**2 * (c[j] - c[i]) ** 2) == 1, (k, x, y)
    for D, t in enumerate([x, y]):
        mat[k, 2 * i + D] = -t * w ** max(-m, 0)
        mat[k, 2 * j + D] = t * z ** (-n) * w ** max(m, 0)
    cell[k, :] = s.Matrix([[x * x, x * y, 2 * y * y]]).expand()
R = mat.subs({z: 1, w: 1}).row_join(cell)


def field(A):
    return s.polys.matrices.DomainMatrix.from_Matrix(A, extension=True).to_field()


def ns(A):
    return field(A).nullspace().to_Matrix().T


J = [k for k, e in enumerate(E) if not any(e[2:])]
N = ns(mat[J, :])
external = [k for k in range(22) if k not in J]
U = (mat[external, :] * N).expand()


def weights():
    # Prescribe entry 20 = 1/6, normalizing both horizontal stresses to 1.
    S = R.T.col_join(s.eye(22)[20, :])
    target = s.Matrix([0] * 20 + [1, 0, 1, s.Rational(1, 6)])
    T, cols = field(S.row_join(target)).rref()
    assert cols == tuple(range(22))
    v = T.to_Matrix()[:22, -1]
    assert (S * v - target).expand().is_zero_matrix
    return v
