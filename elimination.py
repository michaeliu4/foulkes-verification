"""Check the seven eliminations in the gap-two identity. Python 3, standard library."""
from collections import defaultdict

# Keys are the exponents of (q, r, e, w, t). Only q needs negative powers.
zero = (0,) * 5


def poly(u):
    if isinstance(u, int):
        return Laurent({zero: u}) if u else Laurent()
    return u


class Laurent(dict):
    def __add__(self, other):
        s = self.copy()
        for m, c in poly(other).items():
            s[m] = s.get(m, 0) + c
            if not s[m]:
                del s[m]
        return Laurent(s)

    __radd__ = __add__

    def __neg__(self):
        return Laurent({m: -c for m, c in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        s = defaultdict(int)
        for m, c in self.items():
            for n, d in poly(other).items():
                s[tuple(a+b for a, b in zip(m, n))] += c*d
        return Laurent({m: c for m, c in s.items() if c})

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ValueError("Use qi for q inverse")
        v = poly(1)
        for _ in range(n):
            v = v*self
        return v

    def coeff(self, j):
        return Laurent({m[:-1]+(0,): c for m, c in self.items() if m[-1] == j})


q, r, e, w, t = [Laurent({tuple(int(i == j) for j in range(5)): 1})
                 for i in range(5)]
qi = Laurent({(-1, 0, 0, 0, 0): 1})


def N(z):
    return 1 + e*z + w*z**2


D, L, B, C = N(1)*N(qi), q*q*r, w*qi, w*q*r
psi = N(t)*(1-B*t)*(1-C*t)*(
    (1-L*t)*(1-q*r*t)*(1-w*r*t)*(1-w*r*qi*t) - t*t*N(r*t)*N(q*r*t))
H = (1+q)*(1-q*r)*(1-w*q*r*t*t) + (1-r)*w*(1-t)*(1-L*t)
Q = (1-r)*psi - r*w*D*t**4*N(r*t)*H
Y = N(r*t)*(1-t)*(1-B*t)
U = L*N(t)*(1-L*t)*(1-C*t)
counts = []
for i, j in ((0, 0), (1, 1), (2, 2), (3, 3), (6, 10), (5, 9), (4, 8)):
    W = t**i*(q**i*Y - U)
    pivot = q**i - L if j < 4 else w*w*r*r*qi*(q**i - q**6*r)
    if W.coeff(j) != pivot:
        raise ArithmeticError(("pivot", i, j))
    Q = pivot*Q - Q.coeff(j)*W
    counts.append(len(Q))
if Q or counts != [750, 959, 1253, 1187, 1519, 1521, 0]:
    raise ArithmeticError(counts)
print("All seven pivots agree. Support sizes:", counts)
