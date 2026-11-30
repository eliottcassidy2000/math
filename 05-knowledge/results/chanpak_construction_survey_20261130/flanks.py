"""Census of physical profiles for two modules, using the archived row masks."""

from collections import Counter
from itertools import product
import json
import runpy
from pathlib import Path

BANK = Path(__file__).resolve().parents[3] / "session212" / "cycle-levels"


def profile(rows):
    n = len(rows)
    full = (1 << n) - 1
    ends = [[0] * n for _ in range(full + 1)]
    paths = [1] + [0] * full
    for v in range(n):
        ends[1 << v][v] = 1
    for mask in range(1, full + 1):
        paths[mask] = sum(ends[mask])
        for end, count in enumerate(ends[mask]):
            if count:
                exits = rows[end] & ~mask
                while exits:
                    bit = exits & -exits
                    ends[mask | bit][bit.bit_length() - 1] += count
                    exits -= bit
    twice_q = sum(paths[s] * paths[full ^ s] for s in range(full + 1))
    return paths[full], twice_q // 2


def host(a, b, flip):
    # Order 0,1,2,3 followed by the low and high modules.
    u = len(a)
    rows = [0] * (4 + u + len(b))
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            if j < 4:
                forward = not (flip and (i, j) == (0, 2))
            elif i < 4:
                forward = (i != 0) if j < 4 + u else (i == 1)
            elif j < 4 + u:
                forward = a[i - 4] >> (j - 4) & 1
            elif i < 4 + u:
                forward = False
            else:
                forward = b[i - 4 - u] >> (j - 4 - u) & 1
            s, t = (i, j) if forward else (j, i)
            rows[s] |= 1 << t
    return rows


def class_multiplicities(h, q):
    """Used here for h=5 or 91, which force exactly one nonsingleton SCC."""
    root = BANK.parents[1]
    decoder = root / "05-knowledge/results/chanpak_55_105_golden_20261110/targets/check.py"
    inherited = runpy.run_path(str(decoder))
    orders = json.loads(inherited["BANK"].read_text())["orders"]
    result = Counter()
    for key, entries in orders.items():
        n = int(key)
        for code, paths, *_ in entries:
            if paths != h:
                continue
            rows = inherited["decode"](n, int(code))
            _, core_q = profile(rows)
            scale, remainder = divmod(q, core_q)
            if remainder or scale == 0 or scale & (scale - 1):
                continue
            pad = scale.bit_length() - 1
            result[n + pad] += pad + 1
    return dict(sorted(result.items()))


def main():
    bank = {}
    for n in range(1, 8):
        file = BANK / f"classes{n}.rows"
        for line in file.read_text().splitlines():
            rows = tuple(map(int, line.split()))
            bank.setdefault(profile(rows), rows)
    hits = []
    for (h, q), (k, r) in product(bank, repeat=2):
        gain = h * k + h * r - 2 * q * k
        if abs(gain) == 1:
            midpoint = 4 * q * k + (16 * q - 5 * h) * r
            hits.append((midpoint, gain, h, q, k, r))
    hits.sort()
    both = [hit for hit in hits if hit[2] > 1 and hit[4] > 1]
    print("module profiles", len(bank), "ordered unit pairs", len(hits),
          "both nontransitive", len(both))
    for midpoint, gain, h, q, k, r in both[:3]:
        a, b = bank[h, q], bank[k, r]
        print(midpoint, gain, (h, q), (k, r), a, b)
    for h, q in ((91, 628), (5, 64), (5, 32)):
        print("all-order multiplicities", (h, q), class_multiplicities(h, q))
    if both:
        midpoint, gain, h, q, k, r = both[0]
        a, b = bank[h, q], bank[k, r]
        assert profile(host(a, b, False))[0] == midpoint - gain
        assert profile(host(a, b, True))[0] == midpoint + gain


if __name__ == "__main__":
    main()
