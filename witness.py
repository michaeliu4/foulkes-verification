"""Verify the multiplicity table and the three-row transfer, using Python 3.9+.

All arithmetic is integral. Run python witness.py. No inputs or third-party
modules are needed.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from math import prod


def check(value, expected):
    if value != expected:
        raise ArithmeticError(f"expected {expected}, found {value}")


def sign(order):
    return (-1)**sum(i > j for i, j in combinations(order, 2))


def compositions(total, length):
    if length == 1:
        yield (total,)
    else:
        for i in range(total + 1):
            for rest in compositions(total - i, length - 1):
                yield (i,) + rest


def character(n, m, shape):
    """Weight dimension and Schur coefficient in h_n[h_m]."""
    length = len(shape)
    words = list(compositions(m, length))

    @lru_cache(None)
    def weight(r, mu):
        if r == 0:
            return int(not any(mu))
        # Newton's identity, using permutation invariance of the weights.
        total = 0
        for j in range(1, r + 1):
            for w in words:
                v = tuple(sorted((x-j*y for x, y in zip(mu, w)), reverse=True))
                if v[-1] >= 0:
                    total += weight(r-j, v)
        check(total % r, 0)
        return total // r

    coef = 0
    for pi in permutations(range(length)):
        # Multiply by the Weyl denominator and extract shape + rho.
        mu = tuple(sorted((shape[i]-i+pi[i] for i in range(length)), reverse=True))
        if mu[-1] >= 0:
            coef += sign(pi) * weight(n, mu)
    result = weight(n, shape), coef
    weight.cache_clear()
    return result


def factor(edge):
    """Signed terms of [ij][klm], with slots named 1 through 5."""
    pair = divmod(edge, 10)
    triple = sorted(set(range(1, 6)) - set(pair))
    for ij in permutations(pair):
        for klm in permutations(triple):
            # A term chooses one coordinate row for each slot.
            rows = tuple(ij.index(s) if s in ij else klm.index(s) for s in range(1, 6))
            yield sign(ij)*sign(klm), rows


def average(edges):
    """Expand the product, then collect coefficients of orbit averages."""
    poly = {(0,)*15: 1}
    for edge in edges:
        out = defaultdict(int)
        for c, rows in factor(edge):
            indices = [3*s+t for s, t in enumerate(rows)]
            for powers, b in poly.items():
                p = list(powers)
                for i in indices:
                    p[i] += 1
                out[tuple(p)] += b*c
        poly = {p: b for p, b in out.items() if b}
    coeff = defaultdict(int)
    for p, b in poly.items():
        key = tuple(sorted(p[i:i+3] for i in range(0, 15, 3)))
        coeff[key] += b
    return {w: b for w, b in coeff.items() if b}


def moves(words, recipient=(0, 0, 0), old=(), scalar=1):
    """Differentiate once in each old slot, then average over all six."""
    if not words:
        yield tuple(sorted(old+(recipient,))), scalar
        return
    for i, power in enumerate(words[0]):
        if power:
            w, z = list(words[0]), list(recipient)
            w[i] -= 1
            z[i] += 1
            yield from moves(words[1:], tuple(z), old+(tuple(w),), scalar*power)


def transfer(coeff):
    out = defaultdict(int)
    for words, b in coeff.items():
        for key, c in moves(words):
            out[key] += b*c
    return {w: b for w, b in out.items() if b}


def row(vectors, index):
    key = tuple(sorted(tuple(map(int, t)) for t in index.split()))
    return [v.get(key, 0) for v in vectors]


def main():
    shapes = [((12, 6, 6, 6), 3, 4), ((10, 8, 6, 4, 2), 3, 14),
              ((22, 6, 2), 6, 6), ((8, 6, 6, 6, 4), 1, 1), ((12, 12, 6), 5, 6)]
    for shape, s, t in shapes:
        x, y = character(5, 6, shape), character(6, 5, shape)
        check((x[1], y[1]), (s, t))
        print(shape, "multiplicities", x[1], y[1])
    kernel_shape = (12, 12, 6)
    check((character(5, 6, kernel_shape)[0], character(6, 5, kernel_shape)[0]), (1309, 1527))
    F = [average(E) for E in ([12]*6, [12]*4+[13]*2, [12]*4+[34]*2,
                              [12, 13, 14]*2, [12, 13, 34]*2)]
    relation = (491, 13950, -55125, -48600, 132300)
    reference = row(F, "600 600 060 060 006")
    check(sum(c*v for c, v in zip(relation, reference)), 105792)
    images = [transfer(v) for v in F]
    labels = set().union(*images)
    check(len(labels), 1527)
    for m in labels:
        check(sum(c*v.get(m, 0) for c, v in zip(relation, images)), 0)
    print("Nonzero source coefficient 105792, all 1527 image coefficients zero.")
    indices = ("050 050 401 401 302 122", "050 401 311 131 131 302",
               "320 050 311 311 221 113", "500 230 050 311 131 104")
    scales = (960, 13824, 768, 192)
    matrix = ((0, 0, -12, 0), (0, 6, 0, -1), (0, -114, 0, 117), (-450, 32, 114, -43))
    for label, scale, entries in zip(indices, scales, matrix):
        check(row(images[:4], label), [scale*x for x in entries])
    det = sum(sign(pi)*prod(r[j] for r, j in zip(matrix, pi)) for pi in permutations(range(4)))
    check(det, 3175200)
    print("Scaled minor", det, "sparse rank 4")


if __name__ == "__main__":
    main()
