"""Check the full interpolation against arbitrary tapes and arbitrary paths.
Run python3 gilbreath_turns.py.  Bits in increasing rank order, L=0, R=1.
"""
from itertools import product


def triangle(word):
    rows = [word]
    while len(rows[-1]) > 1:
        a = rows[-1]
        rows.append([x ^ y for x, y in zip(a, a[1:])])
    return rows


def pulse_check(word, path):
    n = len(word) - 1
    # Orient so the first deletion is L.
    if path and path[0]:
        path = tuple(1-d for d in path)
        word = word[::-1]
    rows = triangle(word)
    l, v, prev = 0, n-1, 0
    pulses = [(n, n-1, rows[n][0])]
    H = turns = odd_turns = odd_skips_on_odd_turns = 0
    for d in path:
        k = v-l
        skip = rows[k][l+d]
        active = rows[k+1][l]
        H += skip
        turns += d != prev
        if prev != d and active:
            odd_turns += 1
            odd_skips_on_odd_turns += skip
        pulses.append((k, v, rows[k][l+prev]))
        prev = d
        v -= d
        l += 1-d
    pulses.append((0, v, word[l+prev]))
    cost = sum(b for _, _, b in pulses[1:-1])
    assert cost == H+odd_turns-2*odd_skips_on_odd_turns
    assert cost <= H+turns
    reconstructed = [0]*(n+1)
    for j, v, bit in pulses:
        if bit:
            for i in range(n+1):
                # Python sign-extends negative integers in bit operations.
                reconstructed[i] ^= int((v-i) & j == j)
    assert list(word) == reconstructed
    return cost, H, turns


def winner_bill(gaps):
    from winner_board_tolls import diff
    rows = [gaps]
    while len(rows[-1]) > 1:
        rows.append(diff(rows[-1]))
    i = h = odd_turns = j = z = c = w = paid = 0
    path = []
    for k in range(len(gaps)-1, 0, -1):
        left, right = rows[k-1][i:i+2]
        assert left != right
        d = int(right > left)  # 1 for keeping right child, deleting left
        turn = bool(path and path[-1] != 1-d)
        path.append(1-d)
        active, skip = abs(left-right), min(left, right)
        paid += skip
        h += skip & 1
        if turn and active & 1:
            odd_turns += 1
            j += skip & 1
            z += skip == 0
        if (max(left, right) if turn else skip) & 1:
            c += 1
            w += (k ^ (2*k)).bit_count()//2
        i += d
    assert c == h + odd_turns - 2*j and c <= paid+z
    labels = [0]
    for g in gaps:
        labels.append(labels[-1] ^ (g&1))
    assert pulse_check(labels, path)[:2] == (c,h)
    return paid, h, odd_turns, j, z, c, w


def compare_winners():
    from winner_board_tolls import ancestor, check, odd_primes
    p = odd_primes(14000)[1200:1603]
    actual = [(y-x)//2 for x,y in zip(p,p[1:])]
    bits = [g&1 for g in actual]
    print("input payment H To J Z C W")
    print("primes", *winner_bill(actual))
    for wheel in (3, 15, 105):
        lifted = check(bits, ancestor(bits), 1, 0, wheel, 16*wheel**2)
        print(wheel, *winner_bill(lifted))


if __name__ == "__main__":
    compare_winners()
    for n in range(1, 10):
        total = tight_zero = 0
        for word in product(range(2), repeat=n+1):
            for path in product(range(2), repeat=n-1):
                c, h, t = pulse_check(word, path)
                total += 1
                tight_zero += h == 0 and c == t == max(n-2, 0)
        assert tight_zero
        print(n, total, tight_zero)
