"""Exhaustive checks for GILBREATH-SOLID-MERGERS.md. No dependencies."""
from itertools import product
from collections import Counter


def parents(bits, first):
    w = [first]
    for x in bits:
        w.append(w[-1] ^ x)
    return tuple(w)


def walk_back(bits, choices, labels):
    v = bits
    for first in choices:
        v = parents(v, first)
        labels = [j if v[j] else j+1 for j in labels]
    return v, labels


def actual(row, T):
    """Track larger parents directly, retaining no label at a tie."""
    row = tuple(row)
    roots = list(range(len(row)))
    for _ in range(T):
        roots = [roots[i] if x > y else roots[i+1] if y > x else None
                 for i, (x, y) in enumerate(zip(row, row[1:]))]
        row = tuple(abs(x-y) for x, y in zip(row, row[1:]))
    return row, roots


def sharp_core(L, T):
    P = 1 << ((T+1).bit_length()-1)
    bits = tuple(int(i % P == P-1) for i in range(L+P-1))
    for _ in range(T+1-P):
        bits = parents(bits, 0)
    return tuple(4*b for b in bits)


def dyadic_tests():
    cases = flanks = 0
    for T in range(11):
        P = 1 << ((T+1).bit_length()-1)
        for L in range(1, 14):
            lower = (L+P-1)//P
            best = L
            for choices in product((0, 1), repeat=T):
                bits, labels = walk_back((1,)*L, choices, list(range(L)))
                core = tuple(4*b for b in bits)
                row, roots = actual(core, T)
                assert row == (4,)*L and roots == labels
                assert all(x <= y for x, y in zip(roots, roots[1:]))
                assert max(Counter(roots).values()) <= P
                best = min(best, len(set(labels)))
                cases += 1
                if T <= 5 and L <= 5:
                    ways = 0
                    for a, b in product(range(5), repeat=2):
                        z, origins = actual((a,)+core+(b,), T)
                        if z == (1,)+(4,)*L+(1,):
                            assert a in (1, 3) and b in (1, 3)
                            assert origins[1:-1] == [j+1 for j in labels]
                            ways += 1
                    assert ways == 1
                    flanks += 1
            assert best == lower
    for T in range(40):
        P = 1 << ((T+1).bit_length()-1)
        for L in range(1, 3*P+2):
            core = sharp_core(L, T)
            row, roots = actual(core, T)
            assert row == (4,)*L and len(set(roots)) == (L+P-1)//P
    print("binary lifts", cases, "flanked cores", flanks)


def waiting_tests():
    checked = 0
    for d in range(1, 10):
        a = d & -d
        for inside in product((0, 1), repeat=d-1):
            word = (1,)+inside+(1,)
            for h in range(9):
                # Directly test divisibility via the first low Taylor coefficients.
                ok = all(sum(b for j, b in enumerate(word[:-1]) if j & k == k) % 2 == 0
                         for k in range(min(h, a)))
                counts = 0
                for choices in product((0, 1), repeat=h):
                    row = word
                    i, j = 0, d
                    for c in choices:
                        row = parents(row, c)
                        i += 1-row[i]
                        j += 1-row[j]
                        if j-i != d:
                            break
                    else:
                        counts += 1
                    checked += 1
                assert counts == (1 << min(h, a) if ok else 0)
    print("stall paths", checked)


def merge_tests():
    H = 12
    times = Counter()
    total = 0
    for sequence in product((0, 1), repeat=H):
        v, labels = (1, 1), [0, 1]
        for t, c in enumerate(sequence, 1):
            v, labels = walk_back(v, (c,), labels)
            if labels[0] == labels[1]:
                times[t] += 1
                break
        else:
            times[0] += 1
        total += labels[1]-labels[0]
    assert total == 2**H
    print("first merge counts at steps 1…12, then unresolved",
          [times[i] for i in range(1, H+1)]+[times[0]])
    example = (0, 1, 0, 1, 0, 1, 0, 5, 0, 1, 2, 3, 4, 5, 6, 1)
    assert actual(example, 7) == ((4,)*9, [7]*8+[14])
    assert actual((1, 1, 6, 0, 1), 2) == ((5, 1, 5), [2, 2, 2])


def preimages(row, cap):
    def extend(v):
        if len(v) == len(row)+1:
            yield v
            return
        jump = row[len(v)-1]
        for x in {v[-1]+jump, v[-1]-jump}:
            if 0 <= x <= cap:
                yield from extend(v+(x,))
    for x in range(cap+1):
        yield from extend((x,))


def cap_five():
    count = 0
    for L in range(1, 8):
        words = [(4,)*L]
        for T in range(1, 7):
            words = [v for row in words for v in preimages(row, 5)]
            P = 1 << ((T+1).bit_length()-1)
            best = L
            for word in words:
                row, roots = actual(word, T)
                assert row == (4,)*L and max(Counter(roots).values()) <= P
                best = min(best, len(set(roots)))
                count += 1
            assert best == (L+P-1)//P
    print("cap-five lifts", count)


if __name__ == "__main__":
    dyadic_tests()
    cap_five()
    waiting_tests()
    merge_tests()
