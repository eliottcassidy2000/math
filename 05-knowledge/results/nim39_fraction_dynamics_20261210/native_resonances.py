"""Exact low-frequency Walsh optimizers for ordinary affine Collatz sections."""
from collections import defaultdict
from itertools import combinations
from math import gcd
import argparse


def parity_words(width):
    words = []
    for address in range(1 << width):
        state = address
        count = offset = word = 0
        for bit in range(width):
            if state & 1:
                state = (3 * state + 1) // 2
                count += 1
                offset = 3 * offset + (1 << bit)
                word |= 1 << bit
            else:
                state //= 2
        words.append((count, offset, word, address))
    return sorted(words)


def isolated_centers(width):
    size = 1 << width
    words = parity_words(width)
    groups = defaultdict(list)
    for left, right in combinations(words, 2):
        count, offset, word, address = left
        if count != right[0]:
            continue
        numerator = right[1] - offset
        lowbit = numerator & -numerator
        for gap in range(lowbit, size, 2 * lowbit):
            denominator = 3**count * gap
            common = gcd(numerator, denominator)
            center = (numerator // common, denominator // common)
            groups[center].append((gap, address, right[3], word ^ right[2]))
    depth = 1
    while True:
        modulus = 1 << depth
        positive = {p * pow(q, -1, modulus) % modulus for p, q in groups}
        signed = positive | {-v % modulus for v in positive}
        if len(signed) == 2 * len(groups):
            break
        depth += 1
    best, second, winners = -1, -1, []
    # Largest pair lists first provide a lower bound for skipping small lists.
    for (p, q), pairs in sorted(groups.items(), key=lambda item: -len(item[1])):
        if 4 * len(pairs)**2 < second:
            continue
        inverse = q * pow(p, -1, size) % size
        pairs = [(gap, inverse*x % size, inverse*y % size, s*size)
                 for gap, x, y, s in pairs]
        for shift in range(size):
            hist = {}
            score = 0
            for gap, x, y, base in pairs:
                a, other = (x+shift) % size, (y+shift) % size
                if a-other == gap:
                    key = base + (a ^ other)
                    previous = hist.get(key, 0)
                    score += 8*previous + 4
                    hist[key] = previous+1
            if score > best:
                second, best, winners = best, score, []
            elif score < best:
                second = max(second, score)
            if score == best:
                winners.append((p, q, shift))
    print(f"r={width} positive_centers={len(groups)} separation_bits={depth} "
          f"maximum_positive={best}/{size**2} second={second}/{size**2} winners={sorted(winners)}")


def finite_bridge(h, width=4):
    size, n = 1 << width, 1 << h
    words = parity_words(width)
    pairs = [(first[3], other[3], 3**first[0], first[1]-other[1], first[2]^other[2])
             for first, other in combinations(words, 2) if first[0] == other[0]]
    best, second, winners = -1, -1, []
    for slope in range(1, n, 2):
        inverse = pow(slope, -1, size)
        for shift in range(size):
            hist = defaultdict(int)
            for x, y, mult, offset, s in pairs:
                a, b = (inverse*x+shift) % size, (inverse*y+shift) % size
                diff = mult*slope*(a-b) + offset
                if diff % n == 0:
                    hist[a^b, s] += 2 if (diff//n) % 2 == 0 else -2
            score = sum(v*v for v in hist.values())
            if score > best:
                second, best, winners = best, score, []
            elif score < best:
                second = max(second, score)
            if score == best:
                winners.append((slope, shift))
    print(f"h={h} r={width} maximum_positive={best}/{size**2} "
          f"second={second}/{size**2} winners_mod_n_and_size={winners}")


def small_packet(h, width=4):
    n, size = 1 << h, 1 << width
    q = [0]
    for _ in range(h+1):
        half = len(q)
        nxt = [0]*(2*half)
        for x in range(half):
            nxt[2*x] = 2*q[x]
            nxt[2*x+1] = 1 + 2*q[(3*x+2) % half]
        q = nxt
    best, winners = -1, []
    for c in range(1,n,2):
        for b in range(n):
            values = [q[(c*x+b) % (2*n)] for x in range(n)]
            hist = defaultdict(int)
            for base in range(0, n, size):
                for i, j in combinations(range(size),2):
                    s = values[base+i] ^ values[base+j]
                    if s & (n-size) == 0:
                        hist[i^j, s % size] += 2 if s<n else -2
            score = sum(v*v for v in hist.values())
            if score > best:
                best, winners = score, []
            if score == best:
                winners.append((c, -b*pow(c,-1,n) % n))
    print(f"h={h} r={width} maximum_positive={best}/{n**2} "
          f"winning_full_shifts={winners}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("centers","bridge","small"))
    parser.add_argument("lower",type=int)
    parser.add_argument("upper",type=int)
    args = parser.parse_args()
    for w in range(args.lower,args.upper+1):
        if args.mode == "centers":
            isolated_centers(w)
        elif args.mode == "bridge":
            if w<8:
                parser.error("four-bit equal-count bridge requires h>=8")
            finite_bridge(w)
        else:
            if w<4:
                parser.error("a four-bit packet requires h>=4")
            small_packet(w)
