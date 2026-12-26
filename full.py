"""Direct 3D cell with strain, equilibrium and the exceptional wave."""

from model import X, c, E, s, g, ax, ay, H, field, weights
from itertools import product


def assemble():
    # Physical y = sqrt(2)*Y. Use the dual velocity variable sqrt(2)*v_y.
    rows = []
    forces = []
    F = weights()
    vertical = (1 - sum(t / 4 for t, (i, j, _, _) in zip(F, E) if c[i] != c[j])) / 10
    for i in range(10):
        for j in range(i, 10):
            for n, m, h in product(range(-1, 2), repeat=3):
                if i == j and (n, m, h) <= (0, 0, 0):
                    continue
                x, y, t = (
                    s.expand(X[j][0] + n * ax - X[i][0]),
                    s.expand(X[j][1] + m * ay - X[i][1]),
                    h + H * (c[j] - c[i]),
                )
                if s.expand(x * x + 2 * y * y + t * t) != 1:
                    continue
                rows.append((i, j, m, x, y, t))
                if i == j:
                    forces.append(vertical)
                else:
                    forces.append(F[E.index((i, j, n, m))] / (1 + int(c[i] != c[j])))
    return rows, s.Matrix(forces)


def matrices(rows):
    R = s.zeros(len(rows), 36)
    W = s.Matrix([[0, -1], [1, 1 - 4 * g / 5]])
    B = s.zeros(2 * len(rows), 60)
    for k, (i, j, m, x, y, t) in enumerate(rows):
        for u, v in enumerate((x, y, t)):
            R[k, 3 * i + u] -= v
            R[k, 3 * j + u] += v
            for col, M in [(3 * i + u, -s.eye(2)), (3 * j + u, W**m)]:
                B[2 * k : 2 * k + 2, 2 * col : 2 * col + 2] += v * M
        R[k, 30:] = s.Matrix([[x * x, 2 * y * y, t * t, x * y, x * t, y * t]])
    return R.expand(), B.applyfunc(s.radsimp).expand()


def balance(R, v):
    assert all(t > 0 for t in v)
    expected = s.Matrix([0] * 30 + [1, 1, 1, 0, 0, 0])
    assert (R.T * v - expected).expand().is_zero_matrix


if __name__ == "__main__":
    rows, v = assemble()
    assert len(rows) == 48
    R, B = matrices(rows)
    balance(R, v)
    assert field(R).rank() == 33
    print("48 direct contacts; positive equilibrium and isotropic tensor; rank 33")
    for i in range(48):
        bad = v.copy()
        bad[i] += 1
        try:
            balance(R, bad)
        except AssertionError:
            continue
        raise ArithmeticError("bad force")
    print("48 force mutations rejected")
    Z = field(B).nullspace().to_Matrix().T
    assert (
        Z.shape == (60, 2) and (B * Z).expand().is_zero_matrix and field(Z).rank() == 2
    )
    assert all(Z[6 * i + 4 : 6 * i + 6, :].is_zero_matrix for i in range(10))
    print(
        "exceptional character: 96x60 real-field expansion, rank 58, horizontal flex verified"
    )
