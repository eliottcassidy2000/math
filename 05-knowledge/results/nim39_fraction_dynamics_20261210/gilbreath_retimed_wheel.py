"""Two inverse lifts of the same rank-rich first failures."""
from math import gcd
from random import Random

import numpy as np

from gilbreath_weight_six import encode, follow, run_weight


SIGNS = {2: 1, 4: -1, 0: 1, 1: -1, 5: 1, 6: 1}
ANCHOR = {1: "-++--++-", 2: "+--++--+", 3: "+--++--+",
          6: "-+-++-+-", 7: "-++--++-"}
STEM = "+-+-+++--+++-+---+++-+-" + "+"*70 + "-" + "+"*33 + "-"


def choose_a(modulus):
    # Tiny brute-force CRT substitute for the finite probes.
    for a in range(modulus):
        if gcd(a-2, modulus) == 1 and all(
            gcd(a+2*v*sign, modulus) == 1 for v, sign in SIGNS.items()
        ) and all(gcd(a+2*x*(x+1), modulus) == 1 for x in range(modulus)):
            return a
    raise ValueError(modulus)


def lift(word, q, modulus, anchored=False):
    assert q >= 8 and q & (q-1) == 0
    if anchored:
        assert modulus == 105 and q >= 128
        label, target, v = 3, 105, 1
        g = [1, 1]
        for step in STEM:
            g.append(g[-1] + (1 if step == "+" else -1))
        assert len(g) == 130 and g[-1] == target
        g0 = 128
    else:
        a = choose_a(modulus)
        label = (a-2) % (2*modulus)
        if label % 2 == 0:
            label += modulus
        length = modulus * (1 if modulus % 4 == 1 else 3)
        assert q >= length-1
        target, v = 2*length, 2
        g = [1] + list(range(2, target+1, 2))
        g0 = length-1
    for j, value in enumerate(word):
        step = int(value)
        if j:
            if j == 1:
                v += step
            elif not anchored and j == 2:
                v -= step
            elif not anchored and j == 3:
                v += step
            elif step == 1:
                low = (2, 6) if anchored else (1, 5)
                v += 1 if v in low else -1
            else:
                assert step == 4
                v += -4 if v >= 5 else 4
        if anchored:
            cycle = [v*(1 if d == "+" else -1) for d in ANCHOR[v]]
        else:
            inc = v*SIGNS[v]
            cycle = [inc, -inc, -inc, inc]
        count = q-g0 if j == 0 else (1 if j == len(word)-1 else q)
        for i in range(count):
            g.append(g[-1]+cycle[i % len(cycle)])
        if j < len(word)-1:
            assert g[-1] == target
    g = np.asarray(g, dtype=np.int64)
    assert g.min() > 0 and g.max() <= (112 if anchored else target+6)
    labels = np.r_[label, label+2*g.cumsum()]
    assert np.all(np.gcd(labels[3 if anchored else 0:], 2*modulus) == 1)
    row = np.abs(np.diff(np.abs(np.diff(g))))
    assert np.array_equal(row[::q], word) and np.count_nonzero(row) == len(word)
    return g


def check(g, q, m):
    rows = [g.astype(np.int16)]
    for _ in range(len(g)-1):
        rows.append(np.abs(np.diff(rows[-1])))
    assert all(r[0] <= 1 for r in rows[:-1]) and rows[-1][0] == 2
    x, costs, _ = follow(rows, 0)
    assert [k for k, _ in costs] == [1, 2, q+2, q*(1 << m)+2]
    assert sum(run_weight(k) for k, _ in costs) == 6
    return len(g)-1, int(g[x]), costs


def main():
    rng = Random(78557)
    for m, wheel, q, anchor in [(3, 3, 8, False), (4, 5, 8, False),
                                  (4, 15, 64, False), (4, 105, 128, False),
                                  (4, 105, 128, True), (5, 105, 256, True),
                                  (4, 1155, 4096, False), (3, 15015, 65536, False)]:
        bits = [1]+[rng.getrandbits(1) for _ in range((2**m-3)//3 - 1)]
        w, _, _ = encode(m, bits)
        g = lift(w, q, wheel, anchor)
        print(m, wheel, q, "anchored" if anchor else "shifted",
              check(g, q, m) if len(g) <= 10000 else ("inverse only", len(g)-1))


if __name__ == "__main__":
    main()
