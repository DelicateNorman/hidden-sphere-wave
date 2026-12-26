"""Geometry and force checks; distances rounded only outwards."""

from itertools import product, combinations
from model import X, E, ax, ay, H, c, s, R, field, weights


def geometry():
    for i, (x, y) in enumerate(X):
        assert 0 <= y < ay and -ax / 2 < x < ax
        for j, (u, v) in enumerate(X):
            assert abs(x - u) < ax and abs(y - v) < ay
    assert ax > 1 and ay > 1
    found = []
    for i, j in combinations(range(10), 2):
        for n, m in product(range(-1, 2), repeat=2):
            x = X[j][0] - X[i][0] + n * ax
            y = X[j][1] - X[i][1] + m * ay
            q = s.expand(x * x + 2 * y * y + H**2 * (c[i] - c[j]) ** 2)
            if q == 1:
                found.append((i, j, n, m))
            else:
                assert q > s.Rational(129, 100)
    assert found == E

    # A period must send column 1 (at the origin) to some column.
    def period(dx, dy):
        for a, b in X:
            if not any(
                s.expand(a + dx - p - n * ax) == 0
                and s.expand(b + dy - q - m * ay) == 0
                for p, q in X
                for n, m in product(range(-2, 3), repeat=2)
            ):
                return False
        return True

    assert [i for i, (x, y) in enumerate(X) if period(x, y)] == [1]
    print("22 planar pairs, exact distances, primitive horizontal motif")


def saturated():
    # Integer part, with one unit of uncertainty in each rescaled coordinate.
    scale = 100000

    def floor(t):
        k = int(s.floor(scale * t))
        assert k <= scale * t < k + 1
        return k

    sites = [
        (floor(x + i * ax), floor(y + j * ay))
        for x, y in X
        for i, j in product(range(-1, 2), repeat=2)
    ]
    assert (ax**2 + 2 * ay**2) * 36 < 28**2
    worst = 0
    for i, j in product(range(14), repeat=2):
        x = floor(ax * (2 * i + 1) / 28)
        y = floor(ay * (2 * j + 1) / 28)
        worst = max(
            worst,
            min((abs(x - a) + 1) ** 2 + 2 * (abs(y - b) + 1) ** 2 for a, b in sites),
        )
    assert 9 * worst < 4 * scale**2
    print("196 boxes, squared center distance at most", worst, "/", scale**2)


def mixed(colors):
    G = [e for e in E if colors[e[0]] != colors[e[1]]]
    assert len(G) == 16
    reach = {0: (0, 0)}
    dirs = [[] for _ in range(10)]
    for i, j, n, m in G:
        x = X[j][0] - X[i][0] + n * ax
        y = X[j][1] - X[i][1] + m * ay
        dirs[i].append((x, y))
        dirs[j].append((x, y))
    for v in dirs:
        assert field(s.Matrix(v)).rank() == 2
    for _ in range(10):
        for i, j, n, m in G:
            if i in reach:
                reach.setdefault(j, (reach[i][0] + n, reach[i][1] + m))
            if j in reach:
                reach.setdefault(i, (reach[j][0] - n, reach[j][1] - m))
    assert len(reach) == 10
    loops = {
        (reach[i][0] + n - reach[j][0], reach[i][1] + m - reach[j][1])
        for i, j, n, m in G
    }
    assert (1, 0) in loops and (0, 1) in loops
    print("16 split pairs, direction ranks and lattice cycles", sorted(loops))


if __name__ == "__main__":
    geometry()
    saturated()
    mixed(c)
    assert field(R).rank() == 21
    v = weights()
    assert all(t > 0 for t in v)
    load = sum(v[k] for k, (i, j, n, m) in enumerate(E) if c[i] != c[j]) / 4
    assert 0 < load < 1
    print("rank 21, positive stress, vertical load", load)
