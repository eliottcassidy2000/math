"""Finite checks of the paired-bin clock and line costs. Python 3.10+."""
from heapq import heappush, heappop


def require(condition):
    if not condition:
        raise ArithmeticError("failed clock or cost test")


def transitions(x, mask, reversible=False):
    eligible = (1 | (x << 1)) & mask
    flip = eligible
    while flip:
        if not reversible or not (flip & (flip << 1)):
            yield x ^ flip
        flip = (flip - 1) & eligible


def minimum(n, reversible):
    """Minimum doubled trapezoid cost for reversible play, full area otherwise."""
    mask = (1 << n) - 1
    seen = set()
    queue = [(0, 0)]
    while queue:
        cost, x = heappop(queue)
        if x in seen:
            continue
        if x >> (n - 1):
            return cost
        seen.add(x)
        for y in transitions(x, mask, reversible):
            if y not in seen:
                increment = y.bit_count() + (x.bit_count() if reversible else 0)
                heappush(queue, (cost + increment, y))
    raise ArithmeticError("target unreachable")


def check_clock(samples, m):
    end = next(i for i, x in enumerate(samples) if x & (1 << (m - 1)))
    past = 0
    area = 0
    for s in range(2 * end - m + 1):
        now = sum(samples[(s + j) // 2] & (1 << (j - 1)) for j in range(1, m + 1))
        require(s or not now)
        require((past ^ now) & ~(1 | ((past & now) << 1)) == 0)
        area += now.bit_count()
        past = now
    require(past >> (m - 1))
    require(area <= 2 * sum(x.bit_count() for x in samples))


def read_lag(bits, p, end, d, n):
    start = end - n * d
    rows = [0]
    for i in range(1, n * d + 1):
        t = start + i
        # Bit k-1 reads x=1+i-k in the original physical row.
        marks = ((bits[t] ^ (bits[t+p] >> p)) >> start) & ((1 << i) - 1)
        bins = 0
        while marks:
            bins |= 1 << ((marks.bit_length() - 1) // (2 * d))
            marks ^= 1 << (marks.bit_length() - 1)
        rows.append(bins)
    for r in range(d):
        seq = [0] + rows[d-r::d]
        for x, y in zip(seq, seq[1:]):
            require((x ^ y) & ~(1 | (x << 1)) == 0)
        check_clock(seq, n // 2)


def main():
    lower = [0]
    for m in range(1, 13):
        # Twice the finite lower bound from (4), including the endpoint halves.
        lower.append(max([1 if m == 1 else 2*m] + [
            lower[k] + lower[m-k] + min(lower[k], 2*(m-k)) for k in range(1, m)]))
        relaxed, twice = minimum(m, False), minimum(m, True)
        require(lower[m] <= twice <= 4 * relaxed)
        print(m, "old area", relaxed, "twice reversible", twice, "lower", lower[m])
    bits = [1]
    for _ in range(2112):
        v = bits[-1]
        bits.append(v ^ ((v << 1) | (v << 2)))
    count, widest = 0, 0
    for p in range(1, 65):
        length = 0
        for t in range(2048):
            lag = bits[t] ^ (bits[t+p] >> p)
            if t and (lag >> (t-1)) & 1:
                for d in range(1, length//2 + 1):
                    for n in range(2, length//d + 1):
                        read_lag(bits, p, t, d, n)
                        count += 1
                        widest = max(widest, n*d)
            length = 0 if (lag >> t) & 1 else length + 1
    print("terminal date / lag / stride / length tests", count, "widest", widest)


if __name__ == "__main__":
    main()
