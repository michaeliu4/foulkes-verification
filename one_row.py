"""Finite check for the single row of length two below the head (Python 3)."""


def update(f, u, v):
    """Coefficients of f(q)(1-q^u)/(1-q^v) in ascending order."""
    result = [0] * (len(f) + u - v)
    for i in range(len(result)):
        result[i] = ((f[i] if i < len(f) else 0)
                     - (f[i-u] if i >= u else 0)
                     + (result[i-v] if i >= v else 0))
    return result


def multiplicity(f, h):
    distance = len(f) - h
    if distance < 0 or distance % 2:
        return 0
    i = distance // 2
    return f[i] - (f[i-1] if i else 0)


exceptions = []
w = [1]
for a in range(2, 400):
    top = update(w, 2*a, a+2)
    for h in range(1, a):
        shortfall = multiplicity(w, a-h) - multiplicity(w, a+h)
        if shortfall > 0:
            exceptions.append((a, h, shortfall, multiplicity(top, h)))
    w = update(top, 2*a+1, a-1)
if exceptions != [(2, 1, 1, 1), (4, 1, 1, 1), (6, 1, 2, 2), (8, 1, 3, 6)]:
    raise ArithmeticError(exceptions)
print(exceptions)
