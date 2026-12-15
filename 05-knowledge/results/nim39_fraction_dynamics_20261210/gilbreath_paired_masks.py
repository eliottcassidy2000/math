"""Rank savings from paired switches and shared column spaces."""
from itertools import product
from random import Random

from gilbreath_switch_rank import rank, switches, winner_chain, rows


def lowbit(n):
    return n & -n


def columns(B, j, s):
    full = carry = 0
    for v in range(B):
        if j & ~(v+s) == 0:
            full |= 1 << v
            if v+s >= B:
                carry |= 1 << v
    return full, carry


def pairs(B, j, lengths):
    # All translated mask pairs with lowbit of their separation >= lengths.
    for k in lengths:
        for a in range(k, B, 2*k):
            for i in range(B):
                yield (k, i, (i+a) % B)


def test_masks():
    trials = singles = 0
    for B in [2, 4, 8, 16, 32, 64]:
        for j in range(B):
            M, C = zip(*(columns(B, j, s) for s in range(B)))
            assert rank(M) == j+1
            assert sum(bool(c) for c in C) == B-j-1
            singles += B
            for k in [1 << i for i in range(B.bit_length())]:
                group = []
                for _, u, v in pairs(B, j, [k]):
                    group.append(M[u] ^ M[v])
                    trials += 1
                assert rank(group) == max(0, j+1-k)
    print("translations, ordered pairs", singles, trials)


def inspect(word):
    A = rows(word)
    if A[-1][0] < 2:
        return 0, 0
    f = [0]
    for x in word:
        f.append(f[-1] ^ (x & 1))
    spans, _ = winner_chain(A, len(A)-1, 0)
    odd = [(r, t, x) for r, t, x, z, q in spans if q & 1]
    tests = hits = 0
    for B in (2, 4, 8, 16, 32):
        if 2*B > len(f):
            continue
        # Every alignment of a maximal rectangle on this word.
        rho = 0
        for u in range(min(B, len(f)-2*B+1)):
            panel = [sum(b << j for j, b in enumerate(f[i:i+B]))
                     for i in range(u, len(f)-B+1, B)]
            rho = max(rho, rank(a ^ b for a, b in zip(panel, panel[1:])))
        price = 0
        lengths = []
        count = 0
        for r, t, x in odd:
            marks = switches(A[r][x:x+t-r+1])
            count += len(marks)
            for a, b in zip(marks, marks[1:]):
                if A[r][x+a+1] % 2:
                    k = lowbit(b-a)
                    lengths.append(max(0, (r+1) % B + 1 - k))
            options = []
            for p in range(min(B, t-r+1)):
                w = A[r+p+1][x:x+t-r-p] if p < t-r else []
                z = len({i % B for i, y in enumerate(w) if y & 1})
                j = (r+p+1) % B
                options.append(z+min(z, j+1, B-j-1)+4+4*(p > 0))
            price += min(options)
        assert rho <= price
        for s in range(B+1):
            paid = sum(y <= s for y in lengths)
            assert rho <= 2*count+4*len(odd)-paid+s
            tests += 1
            hits += paid > s
    return tests, hits


if __name__ == "__main__":
    test_masks()
    n = m = cases = 0
    for size in range(3, 9):
        for w in product((1, 2, 4, 5), repeat=size):
            a, b = inspect(w)
            n += a
            m += b
            cases += 1
    rng = Random(2048)
    for _ in range(1500):
        # Every long two-letter base has binary Pascal evolution after the switch.
        length = rng.randrange(24, 106)
        w = [rng.choice((1, 4)) for _ in range(length)]
        if rows(w)[-1][0] == 0:
            w[-1] = 5-w[-1]
        a, b = inspect(w)
        n += a
        m += b
        cases += 1
    print("words, rank inequalities, positive savings", cases, n, m)
    B = 16384
    print("area", sum(B-8-min(j+1, B-1-j) for j in range(B)))
    print("all low, exceptions, minimum H at R=4095",
          (B-5+2)//3, (B-9+3)//4, (B-5-3*4095+1)//2)
