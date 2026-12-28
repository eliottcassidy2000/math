"""Exact parameter inequalities for the two depth-two charts."""
from fractions import Fraction
from math import comb


def capacity(m, s):
    """Bound the number of active vertices having >=s active neighbors."""
    if s > 54:
        return 0
    k = m
    if s*s > m:
        k = min(k, m*(s-1)//(s*s-m))
    while k and k*s-comb(k, 2) > m:
        k -= 1
    if s*3080 > 54*m:
        v = 64*m*(3080-m)
        k = min(k, 3080*v//(v+(s*3080-54*m)**2))
    return k


def certificate(m):
    T = [capacity(m, s) for s in range(56)]
    if not any(T[i] > 0 and T[55-i] >= i for i in range(2, 55)):
        return None
    k = T[53]
    lower = m + (m-k+4)//5
    limit = [0, 0, min(m, comb(k, 2))]
    if k <= 100:
        limit[2] = min(limit[2], max(
            min(comb(h, 2), 5*(comb(h, 2)-53*h+m)) for h in range(k+1)))
    last = limit[2]
    for q in range(2, 55):
        k = T[55-q]
        if q >= 3:
            current = comb(k, 2)
            limit.append(limit[-1] + Fraction(current-last, comb(q, 2)))
            last = current
        r = next((j for j in range(q+1, 55) if T[55-j] >= j), 55)
        if limit[q]+T[r] < m:
            return None
        if q % 2:
            # Dividing the two-ended charge by two rounds the final bound up.
            cost = sum(max(0, m-k-limit[i]) for i in range((q+1)//2))
            lower = max(lower, -((-cost)//1))
    return lower


results = [(certificate(m), m) for m in range(1, 3081)]
surviving = [(b, m) for b, m in results if b is not None]
assert min(surviving)[0] == 3014
print("Positive support sizes tested:", len(results))
print("Excluded by degree and occupancy:", len(results)-len(surviving))
print("Minimum lower bound:", min(surviving)[0])
print("Support sizes giving it:", [m for b, m in surviving if b == 3014])
print("Unordered cycles through a leaf:", 3080*54//2)
print("Total moved companion occurrences at least:", 55*3014)
