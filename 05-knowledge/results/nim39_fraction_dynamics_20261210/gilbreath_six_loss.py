"""Finite checks for GILBREATH-SIX-LOSS.md. Run with Python 3, assertions on."""

from itertools import product
from math import comb, gcd, isqrt


def triangle(top):
    ans = [tuple(top)]
    while len(ans[-1]) > 1:
        row = ans[-1]
        ans.append(tuple(abs(x - y) for x, y in zip(row, row[1:])))
    return ans


def formal(top, s):
    rows = [tuple((1, 0) if i == s else (0, a) for i, a in enumerate(top))]
    while len(rows[-1]) > 1:
        row = rows[-1]
        rows.append(tuple((b ^ c, d + e if b ^ c else abs(d - e))
                          for (b, d), (c, e) in zip(row, row[1:])))
    threshold = max(d for row in rows for b, d in row if b)
    return rows, threshold


def trace(a, x, t):
    """Recover the winner from an actual positive apex."""
    assert a[t][x] > 0
    result = []
    for j in reversed(range(t)):
        left, right = a[j][x:x+2]
        assert left != right
        result.append(("L" if left < right else "R", min(left, right)))
        x += int(left < right)
    return x, result[::-1]


def check_contacts():
    primes = [q for q in range(3, 150)
              if all(q % p for p in range(2, isqrt(q) + 1))]
    assert primes[28:30] == [113, 127]
    assert primes[20:] == [q for q in range(79, 150) if gcd(q, 2310) == 1]
    gaps = [(b - a) // 2 for a, b in zip(primes, primes[1:])]
    assert gaps[20:] == [2, 3, 4, 2, 1, 2, 1, 2, 7, 2, 3, 1, 5]
    for x, t, threshold in [(21, 7, 5), (20, 8, 6), (24, 8, 8)]:
        assert formal(gaps[x:x+t+1], 28-x)[1] == threshold
    for h in range(1, 65):
        gaps[28] = h
        a = triangle(gaps)
        if h >= 6:
            assert a[4][20:29] == (1, 1, 1, 0, h-3, 0, 0, 1, h-5)
            assert a[7][21] == h-5 and a[8][20] == h-6
            assert a[8][24] == h-4-abs(1-abs(h-7))
        assert (a[7][21] == a[8][24] == 2) == (h == 7)
        if h == 7:
            assert trace(a, 21, 7) == (28, list(zip("LLLLLLL", [2, 1, 0, 0, 0, 1, 1])))
            assert trace(a, 24, 8) == (28, list(zip("LLLLRRRR", [2, 1, 0, 0, 0, 0, 1, 1])))
    left = [(p - 113) // 2 for p in primes[20:29]]
    right = [(p - 127) // 2 for p in primes[29:]]
    assert left == [-17, -15, -12, -8, -6, -5, -3, -2, 0]
    assert right == [0, 2, 5, 6, 11]

    def anchors(p, h, extra):
        offsets = left + [h + v for v in right] + extra
        return sorted(set(range(p)) - {(-2 * v) % p for v in offsets})

    classes = {2: [0, 1], 3: [1], 5: [2, 3], 7: [0, 2],
               11: list(range(11)), 13: list(range(13))}
    for p, allowed in classes.items():
        for extra in ([], [7]):
            assert [h for h in range(p) if anchors(p, h, extra)] == allowed
    assert [anchors(p, 7, []) for p in classes] == [[1], [2], [3], [1], [3], [1, 5, 7, 9]]
    assert [h for h in range(105) if all(h % p in classes[p] for p in (3, 5, 7))] == [7, 28, 37, 58]
    print("Contacts, wheel, and spike thresholds through H=64 passed")


def check_spikes():
    # Every marked position and all 4^5 choices of the five unmarked heights.
    count = 0
    for s in range(6):
        for flank in product(range(4), repeat=5):
            top = list(flank)
            top.insert(s, 0)
            rows, threshold = formal(top, s)
            assert threshold <= 8 * max(flank)
            for h in {max(0, threshold-1), threshold, threshold+1}:
                top[s] = h
                a = triangle(top)
                predicted = [tuple(h-d if b else d for b, d in row) for row in rows]
                assert (a == predicted) == (h >= threshold)
            # The last h in a set need not be the largest.
            top[s] = threshold + 1
            a = triangle(top)
            for t, row in enumerate(rows):
                for x, (bit, _) in enumerate(row):
                    l, r = s-x, x+t-s
                    assert bit == (l >= 0 and r >= 0 and (l & r) == 0)
                    if bit:
                        source, steps = trace(a, x, t)
                        assert source == s
                        expected = "".join(("L" if l & b else "R") * b
                                           for b in (4, 2, 1) if t & b)
                        assert "".join(letter for letter, _ in steps) == expected
            count += 1
    print(f"{count} spike environments passed")


def check_forms():
    # Every one of 2^5 middle-out orders on every 4^6 top tapes.
    count = winners = 0
    R = 5
    for top in product(range(1, 5), repeat=R+1):
        a = triangle(top)
        for word in product("LR", repeat=R):
            i = s = word.count("L")
            old = {0, top[s]}
            costs, distances = [], []
            winner = True
            for j, step in enumerate(word, 1):
                old_value = a[j-1][i]
                if step == "L":
                    i -= 1
                    new = [a[h][i] for h in range(j+1)]
                else:
                    new = [a[h][i+j-h] for h in range(j+1)]
                cost = new[-2]
                costs.append(cost)
                distances.append(min(abs(u-v) for u in new for v in old))
                old.update(new)
                winner = winner and old_value > cost
                if winner:
                    assert top[s] - sum(costs) == a[j][i] > 0
            charge = sum(max(0, R-j-d.bit_length())
                         for j, d in enumerate(distances, 1))
            for M in range(4):
                n = R - M.bit_length()
                kept = [c for c, d in zip(costs[:n], distances[:n]) if d > M]
                assert comb(n-len(kept), 2) <= charge
                assert all(v-u > M for u, v in zip([0]+sorted(kept), sorted(kept)))
                assert sum(costs[:n]) >= (M+1)*comb(len(kept)+1, 2)
            winners += winner
            count += 1
    print(f"{count} route instances passed, {winners} winning through the apex")


if __name__ == "__main__":
    check_contacts()
    check_spikes()
    check_forms()
