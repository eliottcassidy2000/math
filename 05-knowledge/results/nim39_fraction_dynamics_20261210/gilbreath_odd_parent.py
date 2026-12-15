"""Locate the only possible even winner before a single payment to an odd apex."""
from itertools import product
from math import gcd

from gilbreath_single_branch import compress, generate
from gilbreath_single_cheap_switch import reshape


def odd_path(bits):
    """List of columns in ascending row order in a triangle with odd apex."""
    n = len(bits)-1
    if n == 0:
        assert bits[0] == 1
        return [0]
    if n == 1:
        assert sum(bits) == 1
        return [int(bits[1]), 0]
    mid = 1 << (n.bit_length()-2)
    upper = odd_path([a ^ b for a, b in zip(bits, bits[mid:])])
    z = upper[0]
    if not z:
        lower = odd_path(bits[:mid+1])
    else:
        lower = [z+x for x in odd_path(bits[z:z+mid+1])]
    return lower[:-1]+upper


def locate(row, y=None):
    """Return height before payment, relative date, column, and straight length."""
    if y is None:
        y = odd_path([int(a) & 1 for a in row])
    z = y[0]
    step = 1 if y[1] == z else -1
    length = 1
    while length+1 < len(y) and y[length]-y[length+1] == (step == -1):
        length += 1
    wing = [int(row[z+i*step]) for i in range(1, length+1)]
    assert all(x % 2 == 0 for x in wing)
    h = gcd(*wing)
    if not h:
        return None
    c = [(x//h)&1 for x in wing]
    d = 1
    while d < len(c):
        for i in range(d, len(c)):
            if i & d:
                c[i] ^= c[i-d]
        d *= 2
    t = len(c)-c[::-1].index(1)
    return h, t, y[t], length


def winner(rows):
    i = 0
    events = []
    for t in range(len(rows)-1, 0, -1):
        a, b = rows[t-1][i:i+2]
        if min(a, b):
            events.append((max(a, b), t, i, min(a, b)))
        i += b > a
    return events


def deadline(row):
    """Lower bound on the final payment date, exact with one payment."""
    d = gcd(*row)
    if not d:
        raise ValueError("zero cut")
    w = [x//d for x in row]
    c = [x&1 for x in w]
    step = 1
    while step<len(c):
        for i in range(step, len(c)):
            if i&step:
                c[i] ^= c[i-step]
        step *= 2
    if not c[-1]:
        return len(c)-c[::-1].index(1)
    y = odd_path([x&1 for x in w])
    a = locate(w, y)
    last = a[1] if a else 0
    v = w[y[0]]
    for t in range(1, len(y)):
        if v == 1:
            break
        v = gcd(v, w[y[t] if y[t]<y[t-1] else y[t]+t])
        last = max(last, t)
    assert v == 1
    return last


def exhaustive():
    total = eligible = predictions = hits = late = singles = positive = strict = 0
    first_false = None
    for size in range(2, 8):
        for row in product(range(6), repeat=size):
            rows = [row]
            while len(rows[-1]) > 1:
                v = rows[-1]
                rows.append(tuple(abs(a-b) for a,b in zip(v, v[1:])))
            total += 1
            if not rows[-1][0]:
                continue
            events = winner(rows)
            positive += 1
            last = deadline(row)
            end = events[0][1] if events else 0
            assert last <= end
            strict += last < end
            if len(events) <= 1:
                singles += len(events)
                assert last == end
            if rows[-1][0] % 2 == 0:
                continue
            eligible += 1
            actual = len(events) == 1 and events[0][0] % 2 == 0
            forecast = locate(row)
            if forecast:
                predictions += 1
                if not actual and not first_false and forecast[0] > rows[-1][0] >= 3:
                    first_false = row, forecast, events, rows[-1][0]
            if actual:
                assert forecast and forecast[:3] == events[0][:3]
                hits += 1
                late += forecast[1] < forecast[3]
    print("total odd predicted actual before-end", total, eligible, predictions, hits, late)
    print("positive, one payment, strict lower bound", positive, singles, strict)
    print("first nonconverse with H>X>=3", first_false)


def example(q, r):
    import numpy as np
    if r == 2:
        w, j, left, shift = compress(10, 61039)
        assert shift == 0 and q == 16
        start = (j-left)*q
        row = reshape(w, q, j, bool(left))
    else:
        g, w, shift, start = generate(10, 61039, q, r)
        row = np.abs(np.diff(np.abs(np.diff(g))))
    assert np.count_nonzero(np.diff(w)[2+shift:]) == 484
    s = r+1024*q-1
    u = len(row)+1-s
    d2 = row[u:]
    # The decoder sees only row two of the X-cone.
    y = odd_path([int(a) & 1 for a in d2])
    h, t, x, length = locate(d2, y)
    assert (h, t+2, x+u) == (4, r+q, start)
    # From t+1 through s the parity path is the integer winner.
    # At s+1 it moves one column left into the trailing run of zeroes.
    y.append(-1)
    turns = [(i+2, y[i]+u) for i in range(t+1, len(y)-1)
             if y[i-1]-y[i] != y[i]-y[i+1]]
    pairs = {(j%q, col%q) for j,col in turns}
    assert pairs == {(r, 0)}
    print("Q R H k x_k L turns residues", q, r, h, t+2, x+u, length+2,
          len(turns), pairs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    exhaustive()
    example(16, 2)
    example(256, 4)
    example(2048, 8)
