"""Exact checks for feedback-one counts, tournament resolutions, and the sparse inverse."""
from functools import lru_cache


def require(condition, description):
    if not condition:
        raise ValueError(description)


def hamilton(rows):
    n = len(rows)
    full = (1 << n) - 1
    reachable = [row | (1 << i) for i, row in enumerate(rows)]
    for intermediate in range(n):
        for i in range(n):
            if reachable[i] >> intermediate & 1:
                reachable[i] |= reachable[intermediate]

    @lru_cache(None)
    def suffix(v, left):
        if not left:
            return 1
        if left & ~reachable[v]:
            return 0
        allowed = rows[v] & left
        total = 0
        while allowed:
            bit = allowed & -allowed
            allowed -= bit
            total += suffix(bit.bit_length() - 1, left - bit)
        return total

    incoming = 0
    for row in rows:
        incoming |= row
    sources = full ^ incoming
    if sources.bit_count() > 1:
        return 0
    starts = sources or full
    return sum(suffix(i, full ^ (1 << i)) for i in range(n) if starts >> i & 1)


def spine(m):
    return [sum(1 << j for j in range(i + 1, m)) for i in range(m)]


def binary_apex(m, selected, resolve=False):
    a = m
    rows = spine(m) + [selected]
    for i in range(m):
        if not resolve or not (selected >> i & 1):
            rows[i] |= 1 << a
    return rows


def cut(m, selected):
    return 1 + sum(2 if j-i == 1 else 1 << (j-i-1)
                   for j in range(m) for i in range(j)
                   if selected >> i & 1 and not selected >> j & 1)


def oriented_apex(h):
    m = (h - 2).bit_length()
    a, terminal = m + 1, m
    rows = spine(m + 1) + [0]
    rows[terminal] |= 1 << a
    rows[a] = sum(1 << i for i in range(m) if (h - 2) >> (m-1-i) & 1)
    return rows


def sparse(h):
    digits = bin(h)[2:]
    source, sink = 3 * len(digits), 3 * len(digits) + 1
    rows = [0] * (sink + 1)
    for k, bit in enumerate(digits):
        a, b, c = range(3*k, 3*k + 3)
        rows[a] |= 1 << b
        rows[b] |= 1 << c
        rows[c] |= 1 << a
        # Starts a,b finish c,a (state A). Start c finishes b (state B).
        prev_a = (a-1, a-3) if k else ()
        prev_b = b - 3 if k else source
        for v in prev_a:
            rows[v] |= (1 << a) | (1 << b)
        rows[prev_b] |= (1 << c) | ((1 << a) if bit == "1" else 0)
    rows[a] |= 1 << sink
    rows[c] |= 1 << sink
    return rows


def main():
    cases = 0
    for m in range(1, 9):
        tournaments = [hamilton(binary_apex(m, q, resolve=True)) for q in range(1 << m)]
        require(tournaments == [cut(m, q) for q in range(1 << m)], "Tournament cut")
        for q in range(1 << m):
            h = 1 + sum(1 << (m-1-i) for i in range(m) if q >> i & 1)
            require(hamilton(binary_apex(m, q)) == h, "Semicomplete binary inverse")
            all_resolutions = [tournaments[o] for o in range(1 << m) if o & q == o]
            prefixes = [tournaments[q & ((1 << j) - 1)] for j in range(m + 1)]
            require(max(all_resolutions) == max(prefixes), "Prefix maximizer")
            require((max(prefixes) == h) == (h == 1 or (h > 2 and (h-1) & (h-2) == 0)),
                    "Equality criterion")
            cases += 1
        if m >= 2:
            maximum = (1 << m) - (1 << (m//2)) - (1 << ((m+1)//2)) + 3
            require(max(tournaments) == maximum, "Universal one-apex tournament maximum")
            require(max(tournaments[:1 << (m-1)]) == maximum, "Same maximum with last bit absent")
    print(f"Semicomplete inverse and all tournament resolutions passed for {cases} boards.")
    for h in range(3, 258):
        rows = oriented_apex(h)
        require(all(not (rows[j] >> i & 1) for i in range(len(rows))
                    for j in range(len(rows)) if rows[i] >> j & 1), "Two-way oriented edge")
        require(hamilton(rows) == h, "Oriented inverse")
    require(hamilton([4, 4, 8, 3]) == 2, "Strong oriented two-path boundary")
    for h in range(1, 258):
        rows = sparse(h)
        require(hamilton(rows) == h, "Sparse SCC recurrence")
        require(max(mask.bit_count() for mask in rows) <= 3 and
                max(sum(mask >> j & 1 for mask in rows) for j in range(len(rows))) <= 4,
                "Degree bounds")
        require(sum(mask.bit_count() for mask in rows) <= 9*h.bit_length()-2, "Arc bound")
    print("Oriented and sparse inverse checks passed through count 257.")


if __name__ == "__main__":
    main()
