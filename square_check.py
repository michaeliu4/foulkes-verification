"""Exact checks for the cubic square theorem. Python 3.10+, standard library.

Run python square_check.py. No input files or saved matrices are needed.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb, prod, isqrt


def require(ok):
    if not ok:
        raise ArithmeticError("cubic square check failed")


def partitions(total, limit=None, length=None):
    """Positive parts in decreasing order. Pad with zeros only on request."""
    if total == 0:
        yield () if length is None else (0,) * length
    elif length != 0:
        top = total if limit is None else min(total, limit)
        lower = 1 if length is None else (total + length - 1) // length
        for a in range(top, lower - 1, -1):
            for v in partitions(total-a, a, None if length is None else length-1):
                yield (a,) + v


def ordered(parts):
    return tuple(sorted(parts, reverse=True))


def bareiss(A):
    """In-place fraction-free determinant, with row interchange."""
    last = sign = 1
    for t in range(len(A) - 1):
        hit = next((i for i in range(t, len(A)) if A[i][t]), None)
        if hit is None:
            return 0
        if hit != t:
            A[hit], A[t] = A[t], A[hit]
            sign = -sign
        v = A[t]
        for u in A[t+1:]:
            for j in range(t+1, len(A)):
                x = u[j]*v[t] - u[t]*v[j]
                if x:
                    u[j], rem = divmod(x, last)
                    require(rem == 0)
                else:
                    u[j] = 0
        last = v[t]
    return sign * A[-1][-1]


def rows(r):
    """Return a polynomial matrix as lists of (column, scalar, shifts).
    A term means scalar times the product of (n+shift) over shifts.
    """
    index = {(k, t, mu): j for j, (k, t, mu) in enumerate(
        (k, t, mu) for k in range(r+1) for t in range(r-k+1)
        for mu in partitions(r-k-t))}
    A = []
    for k in range(r+1):
        m = r-k
        for h in range(1, m+1):
            for nu in partitions(m-h):
                row = Counter()
                # Reverse the choice of the elementary symmetric factor.
                for p in range(len(nu)+1):
                    for subset in combinations(range(len(nu)), p):
                        xi = [a-(i in subset) for i,a in enumerate(nu)]
                        xi = [a for a in xi if a]
                        for b in range(p+h+1):
                            t = p+h-b
                            mu = ordered(xi+([b] if b else []))
                            factors = tuple(j for j in range(h-m-1,h+1)
                                            if j not in (h-b-1,h-b))
                            row[index[k,t,mu], factors] += (-1)**p
                A.append([(j,c,v) for (j,v),c in row.items() if c])
    for l in range(r+1):
        for nu in partitions(r-l):
            row = Counter()
            for k in sorted(set(nu) | {0}):
                xi = list(nu)
                if k:
                    xi.remove(k)
                for t in range(l+1):
                    for b in range(l-t+1):
                        c = l-t-b
                        mu = ordered(xi+[i for i in (b,c) if i])
                        row[index[k,t,mu]] += 1
            A.append([(j, a*(nu.count(k) if k else 1),
                       () if k else (-2-len(nu),))
                      for (k,t,mu),j in index.items() if (a:=row[j])])
    require(len(A)==len(index) and all(A))
    return A


def stable(r):
    A = rows(r)
    bound = sum(max(len(v) for _,_,v in row) for row in A)
    values = []
    for n in range(r+3, r+4+bound):
        matrix = [[0]*len(A) for _ in A]
        for dest, row in zip(matrix, A):
            for j,c,v in row:
                dest[j] += c * prod(n+i for i in v)
        values.append(bareiss(matrix))
    first = values[0]
    require(first != 0)
    degree = 0
    for j in range(bound+1):
        require(first*values[0] >= 0)
        if values[0]:
            degree = j
        values = [y-x for x,y in zip(values,values[1:])]
    return len(A), bound, degree


P = 1000003


def add(v, pivots):
    """Reduce a sparse column in place. Pivot on first-derivative rows first."""
    while v:
        i = min(v)
        k = v[i]
        if i not in pivots:
            inv = pow(k, -1, P)
            pivots[i] = {j:(a*inv)%P for j,a in v.items()}
            return True
        for j,a in pivots[i].items():
            u = (v.get(j,0)-k*a) % P
            if u:
                v[j] = u
            else:
                v.pop(j, None)
    return False


@cache
def diagonal(n, total):
    """Third-order coefficients on a basis satisfying the first test."""
    pivots = {}
    for exps in partitions(total, n, n-1):
        for a in sorted(set(exps))[1:]:
            rest = list(exps)
            rest.remove(a)
            col = {}
            for b in set(rest)-{a}:
                C = list(rest)
                C.remove(b)
                col[1,tuple(C)] = (a-b)%P
                diff = comb(a,3)-comb(b,3)
                if diff:
                    col[3,tuple(C)] = diff%P
            require(add(col, pivots))
    return [dict((C,m) for (order,C),m in v.items())
            for (order,_),v in pivots.items() if order==3]


def small(n):
    checked = 0
    for N in range(3,(n*n-3)//2+1):
        pivots = {}
        for k in range(min(n,N+2)):
            for v in diagonal(n,N+1-k):
                col = defaultdict(int)
                for C,m in v.items():
                    for j,sgn in ((k+1,1),(k,-1)):
                        col[ordered(C+(j,))] += sgn*m*(1+C.count(j))
                require(add({i:x%P for i,x in col.items() if x%P},pivots))
        checked += len(pivots)
    return checked


if __name__ == "__main__":
    require(all(P%i for i in range(2,isqrt(P)+1)))
    require(bareiss([[0,1],[4,5]]) == -4)
    require(bareiss([[1,1],[3,3]]) == 0)
    basis = {}
    require(add({1:2,2:3},basis) and not add({1:4,2:6},basis))
    for r, expected in enumerate([(1,1,1),(3,3,2),(7,9,7),(14,24,20),
                                   (26,57,50),(45,124,112),(75,249,230)]):
        result = stable(r)
        print("offset",r,"size, bound, degree",result,flush=True)
        require(result==expected)
    for n in range(3,9):
        print("order",n,"independent marked columns",small(n),flush=True)
