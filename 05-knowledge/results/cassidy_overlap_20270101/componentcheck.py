"""Exact class budgets for connected sets with a fixed pair of coordinates."""
from math import comb

# cap[r][x] is an upper bound at total r and minimum class count x.
cap = [[0]*54 for _ in range(278)]
tested = 0
for b in range(1, 54):
    for a in range(1, 57):
        for h in range(3*a, 3*56+1):
            tested += 1
            r = a+h+b
            d, j = divmod(h, 3)
            x = min(a, b)
            pairs = (r*r-b*b-a*a-3*d*d-j*(2*d+1))//2
            incidences = 53*r+3*b
            top = min(a*min(b, d),
                      *((pairs-k*incidences+comb(k+1, 2)*2968)//comb(5-k, 2)
                        for k in range(4)))
            cap[r][x] = max(top, cap[r][x])
print('Class triples', tested)


def budget(bound, required):
    # Count sites, or half the weight, allowing any small projection.
    values = [max(max(row[:required]), min(max(row), bound)) for row in cap]
    best = [0]*278
    for r in range(5, 278):
        best[r] = max(best[r-1], max(values[i]+best[r-i] for i in range(5, r+1)))
    return best[277]


for available, size, classes in [(969, 483, 16), (808, 375, 13),
                                  (835, 400, 13), (696, 174, 11)]:
    top = budget(size-1, classes)
    assert top < available
    # Failure of this numerical relaxation with the next requirements.
    assert budget(size, classes) >= available
    assert budget(size-1, classes+1) >= available
    print('Required total, size, projection, maximum if excluded',
          available, size, classes, top)
