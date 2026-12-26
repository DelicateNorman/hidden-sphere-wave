"""Maximal minors on the seven free velocities. No sampling of phases."""

from functools import lru_cache
from itertools import combinations
from model import s, g, z, w, U, field, mat, N, J, external

assert field(mat[J, :]).rank() == 13 and len(external) == 9
assert (
    N.shape == (20, 7)
    and field(N).rank() == 7
    and (mat[J, :] * N).expand().is_zero_matrix
)
K = s.QQ.algebraic_field(g)
D = K.poly_ring(z, w)
UU = s.polys.matrices.DomainMatrix.from_Matrix(U).convert_to(D).to_list()


@lru_cache(None)
def det(t):
    n = len(t) - 1
    if n < 0:
        return D.one
    return sum(
        (
            (-1) ** (j + n) * UU[i][n] * det(t[:j] + t[j + 1 :])
            for j, i in enumerate(t)
            if UU[i][n]
        ),
        D.zero,
    )


minors = []
raw = {}
for sel in combinations(range(9), 7):
    d1 = det(sel)
    raw[sel] = s.Poly.from_dict(
        {tuple(m): K.to_sympy(v) for m, v in d1.items()}, (z, w), domain=K
    )
    if not d1:
        continue
    p = (
        s.Poly.from_dict(
            {tuple(m): K.to_sympy(v) for m, v in d1.items()}, (z, w), domain=K
        )
        .terms_gcd()[1]
        .monic()
    )
    minors.append(p)

G = (w - 1) ** 2 * (w**2 - (1 - 4 * g / 5) * w + 1)


def certify(rows):
    assert len(rows) == 32
    polynomials = rows + [s.Poly(p, z, w, domain=K) for p in ((z - 1) ** 2, G)]
    support = sorted({m for p in polynomials for m in p.monoms()})
    A = s.Matrix([[p.coeff_monomial(m) for m in support] for p in polynomials])
    assert len(support) == 19
    assert field(A[:-2, :]).rank() == field(A).rank() == 14
    for p in rows:
        assert s.rem(p.as_expr().subs(z, 1), G, w, extension=g) == 0
    print(
        "32 normalized minors; 19 monomials; span 14 before and after; all remainders zero"
    )


if __name__ == "__main__":
    certify(minors)
    try:
        certify([minors[0] + 1, *minors[1:]])
    except AssertionError:
        print("rejected altered minor")
    else:
        raise ArithmeticError("altered polynomial accepted")
