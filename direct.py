"""Direct determinants in Z[sqrt(5)] on an interpolation grid.
Use all 20 velocity columns, without any nullspace elimination.
"""

from itertools import combinations
from functools import lru_cache
from bloch import raw
from model import X, E, ax, ay, g, s, z, w


@lru_cache(None)
def pair(x):
    b = s.expand(x).coeff(g)
    a = s.expand(x - b * g)
    assert a.is_Integer and b.is_Integer
    return int(a), int(b)


def mul(x, y):
    a, b = x
    c, d = y
    return a * c + 5 * b * d, a * d + b * c


one = (1, 0)
zero = (0, 0)


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def divide(x, y):
    if y == one:
        return x
    a, b = y
    den = a * a - 5 * b * b
    m, n = mul(x, (a, -b))
    assert den and m % den == n % den == 0
    return m // den, n // den


def det(M):
    M = [row[:] for row in M]
    previous = one
    sign = 1
    for i in range(19):
        if M[i][i] == zero:
            j = next((j for j in range(i + 1, 20) if M[j][i] != zero), None)
            if j is None:
                return zero
            M[i], M[j] = M[j], M[i]
            sign = -sign
        pivot = M[i][i]
        for j in range(i + 1, 20):
            u = M[j][i]
            for k in range(i + 1, 20):
                if M[j][k] != zero or (u != zero and M[i][k] != zero):
                    M[j][k] = divide(
                        sub(mul(pivot, M[j][k]), mul(u, M[i][k])), previous
                    )
        previous = pivot
    return mul((sign, 0), M[-1][-1])


def rows(a, b):
    inside = []
    boundary = []
    for i, j, n, m in E:
        row = [zero] * 20
        # Scale positions by 22. Clear negative w exponents.
        for k, t in enumerate((X[j][0] + n * ax - X[i][0], X[j][1] + m * ay - X[i][1])):
            d = pair(22 * t)
            row[2 * i + k] = mul(d, (-(b ** int(m < 0)), 0))
            row[2 * j + k] = mul(d, (a ** int(n < 0) * b ** int(m > 0), 0))
        (inside if n == m == 0 else boundary).append(row)
    return inside, boundary


def compare():
    factor = None
    for a in [2, 0, 1, 3, 4]:
        for b in [3, 0, 1, 2, 4, 5, 6]:
            inside, boundary = rows(a, b)
            assert len(inside) == 13
            for sel in combinations(range(9), 7):
                u, v = det(inside + [boundary[j] for j in sel])
                p = raw[sel]
                assert p.degree(z) <= 4 and p.degree(w) <= 6
                t = p.eval({z: a, w: b})
                if factor is None and t != 0:
                    assert (u, v) != zero
                    factor = s.radsimp((u + v * g) / t).expand()
                assert (u + v * g - (factor or 1) * t).expand() == 0
    assert factor is not None
    print(
        "1260 direct 20x20 determinant evaluations, identical polynomial family up to one nonzero scalar"
    )


if __name__ == "__main__":
    compare()
