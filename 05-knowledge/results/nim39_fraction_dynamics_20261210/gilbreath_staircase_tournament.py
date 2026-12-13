"""Integer checks for the two-sided Gilbreath staircase and its endpoint scores."""
from itertools import product
from math import comb, isqrt


def triangle(gaps):
    cells = {}
    row = list(gaps)
    for t in range(len(gaps)):
        for i, height in enumerate(row):
            cells[i, i+t+1] = height
        row = [abs(a-b) for a, b in zip(row, row[1:])]
    return cells


def positive_lift(wall, readings):
    """Column j starts with the last forbidden site b and grows right by sums."""
    previous = []
    b = 0
    for j, value in enumerate(readings, 1):
        while wall[b+1] < j:
            b += 1
        current = [0]*b + [value]
        for i in range(b+1, j):
            current.append(current[-1] + previous[i-1])
        yield current[-1]
        previous = current


def frontier_weight(k, j):
    rank = (j-1)//2
    return comb(k+1-j+rank, rank)


def audit_identity(gaps):
    cells = triangle(gaps)
    n = len(gaps)
    external = [cells[(j-1)//2, j] for j in range(1, n+1)]
    bits = [x % 2 for x in external]
    maximum = list(positive_lift([2*i for i in range(n+1)], bits))
    for k, gap in enumerate(gaps):
        penalty = sum(comb(k-i, j-1-i)*max(0, cells[i-1, j-1]-v)
                      for (i, j), v in cells.items() if j <= min(2*i, k+1))
        bound = sum(frontier_weight(k, j)*(v % 2)
                    for j, v in enumerate(external[:k+1], 1))
        excess = sum(frontier_weight(k, j)*(v//2)
                     for j, v in enumerate(external[:k+1], 1))
        assert bound == maximum[k]
        assert gap + 2*penalty == bound + 2*excess
        safe = all(h <= 1 for (i, j), h in cells.items() if 2*i < j <= k+1)
        assert (excess == 0) == safe
    return tuple(bits)


def score_roundtrip(R):
    n = len(R)-1
    left = 0
    scores = []
    for i, r in enumerate(R):
        while R[left] < i:
            left += 1
        scores.append(n-r+i-left)
    # Reconstruct using only earlier recovered endpoints.
    left = 0
    recovered = []
    for i, score in enumerate(scores):
        while left < i and recovered[left] < i:
            left += 1
        recovered.append(n+i-left-score)
    assert R == recovered
    return comb(n+1, 3)-sum(comb(s, 2) for s in scores)


def arbitrary_walls(n):
    def extensions(prefix):
        if len(prefix) == n+1:
            yield prefix
            return
        for v in (1, 2, 3):
            yield from extensions(prefix + [prefix[-1]+v])
    for wall in extensions([0]):
        births = [u+1 for u in wall if u < n]
        for bits in product((0, 1), repeat=len(births)):
            chosen = {j for j, bit in zip(births, bits) if bit}
            readings = [1+int(j in chosen) for j in range(1, n+1)]
            gaps = tuple(positive_lift(wall, readings))
            assert all(gaps)
            R = [min(n, u+int(u+1 in chosen)) for u in wall]
            for (i, j), height in triangle(gaps).items():
                assert (height >= 2) == (j <= R[i])
            score_roundtrip(R)
            yield 1


def prime_data(n):
    limit = 1_300_000
    sieve = bytearray([1])*(limit+1)
    for p in range(2, isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((limit-p*p)//p+1)
    primes = [p for p in range(3, limit+1, 2) if sieve[p]]
    row = [(primes[i+1]-primes[i])//2 for i in range(n)]
    R = list(range(n+1))
    contacts = []
    t = hot = 0
    while row:
        sites = [i for i, h in enumerate(row) if h >= 2]
        if not sites:
            break
        assert sites[0] > 0 and 3*t <= sites[0]
        if 3*t == sites[0]:
            contacts.append((sites[0], t))
        for i in sites:
            R[i] = i+t+1
        hot += len(sites)
        row = [abs(a-b) for a, b in zip(row, row[1:])]
        t += 1
    for i in range(1, n+1):
        R[i] = max(R[i], R[i-1])
    area = sum(r-i for i, r in enumerate(R))
    corners = sum(r > i and (not i or R[i-1] < r) for i, r in enumerate(R))
    return primes[n], hot, area, corners, t, score_roundtrip(R), contacts


def main():
    words = {audit_identity(word) for word in product(range(1, 5), repeat=6)}
    assert len(words) == 64
    print("Checked 4096 tapes and all 64 parity words.")
    print("Wall and boundary choices through six gaps:", sum(arbitrary_walls(6)))
    n = 80
    fib = [0, 1]
    while len(fib) < n+2:
        fib.append(fib[-1]+fib[-2])
    wall = [2*i for i in range(n+1)]
    assert list(positive_lift(wall, [1]*n)) == fib[2:]
    assert list(positive_lift(wall, [1, 0]*(n//2))) == fib[1:-1]
    assert list(positive_lift(wall, [1, 0, 0]*4))[:8] == [1, 1, 1, 2, 3, 4, 6, 10]
    for slope in range(1, 8):
        steeper = [0] + [i+1+i//slope for i in range(1, n+1)]
        expected = [sum(comb(k+1-j+j//(slope+1), j//(slope+1))
                        for j in range(1, k+2)) for k in range(n)]
        assert list(positive_lift(steeper, [1]*n)) == expected
        if slope == 3:
            assert expected[:8] == [1, 2, 3, 4, 6, 9, 13, 18]
    for n, stats in [(159, (947, 489, 890, 58, 14, 2542)),
                     (100_000, (1_299_743, 826_181, 1_797_125, 33_362, 96, 15_426_617))]:
        observed = prime_data(n)
        assert observed[:-1] == stats
        assert observed[-1] == [(21, 7), (24, 8)]
        print(n, observed)


if __name__ == "__main__":
    main()
