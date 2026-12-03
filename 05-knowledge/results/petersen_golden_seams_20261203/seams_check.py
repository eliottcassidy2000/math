"""Check the 32 padded labelled boards, query signatures and cubic seam."""
from pathlib import Path
import sys

prior = Path(__file__).resolve().parent.parent / "five_site_fermat_lifts_20261203"
sys.path.insert(0, str(prior))
from lift_check import entropy
from synchronized_check import fixture, flips, theta


queries = (
    [((9, 11, 12), 4, (1, 0, 0, 0)),
     ((19, 20, 30, 32), 6, (0, 1, 0, -1)),
     ((14, 20, 22, 25, 27, 30, 32), 14, (0, -1, -1, -1))],
    [((75, 77), 4, (0, 0, -1, 0)),
     ((69, 70, 87, 88), 4, (0, 1, 0, 1)),
     ((1, 12, 13, 14, 69, 70, 88, 90), 12, (1, 1, 0, -1))],
)


def run(septuple):
    _, start, marks, edges, _, h, _ = fixture(septuple)
    n = len(start)
    corners = []
    signatures = set()
    for mask in range(16):
        bits = [(mask >> i) & 1 for i in range(4)]
        board = flips(start, [e for e, selected in zip(edges, bits) if selected])
        corners.append([board[v].bit_count() + 1 for v in marks])
        extended = [r | (1 << (n+1)) for r in board]
        extended += [((1 << n)-1) | (1 << (n+1)), 0]
        weight_cuts = ((9,10,14,21,22,26,27,32,33), (10,11,12,69,70,77,78,89,90))
        assert entropy(extended, weight_cuts[septuple]) == 10 + 2*sum(bits)
        observed = []
        for cut, base, coefficients in queries[septuple]:
            value = entropy(extended, cut)
            assert value == base + 2 * sum(c*b for c, b in zip(coefficients, bits))
            observed.append(value)
        signatures.add(tuple(observed))
    assert len(signatures) == 16
    lo, hi = corners[0], corners[-1]
    slope = (-5, 2)[septuple]
    assert sum(lo) == sum(hi)
    assert sum(x*x for x in hi) - sum(x*x for x in lo) == 2 * slope
    assert sum(map(theta, lo)) == (h-1)//2
    for s in (0, 1, 2, 7, 31, 65537):
        assert sum(theta(x+s) for x in hi) - sum(theta(x+s) for x in lo) == 1+s*slope
    print("Original order, padded signatures, gain with one sink:", n, len(signatures), 1+slope)


def calibrated_septuple():
    from synchronized_check import chain
    core = fixture(True)[0]
    # Physical labels put the suffix first and the prefix last.
    board = chain(76) + [((1 << 76)-1) | (r << 76) for r in core]
    board += [(1 << j)-1 for j in range(92, 102)]
    edges = [(84, 88), (22, 21), (27, 26), (35, 34)]
    marks = (21, 26, 35, 61, 101)
    cuts = [(25,27), (20,22,26,35,36,80,84,86,89), (20,21,33,34,86)]
    values = []
    for mask in range(16):
        state = flips(board, [e for i,e in enumerate(edges) if mask >> i & 1])
        s = sum(theta(state[v].bit_count()+1) for v in marks)
        assert s == 229379 + sum(d for i,d in enumerate((0,253,378,-630)) if mask >> i & 1)
        values.append(tuple(entropy(state, cut) for cut in cuts))
    assert len(set(values)) == 16
    for mask, observed in enumerate(values):
        a,b,c,d = [(mask>>i)&1 for i in range(4)]
        assert observed == (4-2*c, 16+2*(-a-b+d), 6+2*(b+d))
    print("Separated 102-site septuple: base and single-bit changes:",
          values[0], [tuple(b-a for a,b in zip(values[0],values[1<<i])) for i in range(4)])


def candidate_rows():
    from itertools import product
    from synchronized_check import layers
    for h, expected in [(233,(5,1)), (1631,(10,4)), (65537,(85,2)), (458759,(441,6))]:
        n = (h-1)//2
        low = list(layers(n))
        transitions = set()
        for old in low:
            for change in product((-1,0,1), repeat=5):
                new = tuple(x+d for x,d in zip(old,change))
                if min(new) >= 2 and sum(map(theta,new)) == n+1:
                    transitions.add((old, tuple(sorted(new))))
        assert (len(low),len(transitions)) == expected
        if h == 65537:
            for old,new in transitions:
                from collections import Counter
                deleted = Counter(old) - Counter(new)
                if sum(deleted.values()) <= 3:
                    assert deleted == Counter({27:2,37:1})
                    assert old == (25,27,27,37,45) and new == (25,26,26,38,45)
        print("Height, positive source diagrams, adjacent target pairs:",h,*expected)


if __name__ == "__main__":
    for which in (0, 1):
        run(which)
    calibrated_septuple()
    candidate_rows()
