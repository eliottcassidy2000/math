"""Finite-state coverage proof for decimal and dyadic width aliases."""
from collections import deque
from functools import lru_cache
from itertools import product


# Fractional remainders are represented exactly as a + b*phi.
# Only retain paths with both coefficients of each remainder in {-1,0,1}.
# This is a sufficient construction, so no converse to this pruning is used.
SIGNS = (-1, 0, 1)


@lru_cache(None)
def steps(state, digit, sign, first):
    p, q, x, y, a, b, total = state
    out = []
    for s, t in product(SIGNS, (0,) if first else SIGNS):
        if a*s == 1 or b*t == 1:
            continue
        # phi*(p+q*phi)+s-digit and (phi-1)*(x+y*phi)+t-sign*digit
        P, Q = q+s-digit, p+q
        X, Y = y-x+t-sign*digit, x
        if max(abs(P), abs(Q), abs(X), abs(Y)) <= 1:
            out.append((P, Q, X, Y, s, t, (total+s+t) % 4))
    return out


# Give each deterministic subset an integer address, so residues can
# arrive independently at the same address with no repeated subset work.
subsets = [frozenset([(0, 0, 0, 0, 0, 0, 0)])]
address = {subsets[0]: 0}


@lru_cache(None)
def advance(k, digit, sign, first=False):
    new = frozenset(n for s in subsets[k] for n in steps(s, digit, sign, first))
    if new not in address:
        address[new] = len(subsets)
        subsets.append(new)
    return address[new]


@lru_cache(None)
def finish(k, digit):
    for p, q, x, y, a, b, total in subsets[k]:
        for s in SIGNS:
            if a*s == 1 or b*s == 1 or (total+s) % 4 != 2:
                continue
            # phi*(p+q*phi)+(phi-1)*(x+y*phi)+s-digit = 0
            if q+y-x+s-digit == 0 and p+q+x == 0:
                return True
    return False


def prove():
    modulus, period = 480, 48
    lucas = [2, 1]
    while len(lucas) < period+2:
        lucas.append((lucas[-1]+lucas[-2]) % modulus)
    assert lucas[:2] == lucas[-2:]
    assert all(v % 5 and v % 32 for v in lucas)
    seen = set()
    todo = deque()

    def visit(key):
        if key not in seen:
            seen.add(key)
            todo.append(key)

    for j in range(period):
        visit((advance(0, 1, (-1)**j, True), 1, (j-1) % period, lucas[j]))
    bad = set()
    while todo:
        k, prev, j, residue = todo.popleft()
        if j == 0:
            # Special final unit weighs 1, permitted only after a 1.
            for unit in range(1+prev):
                if not finish(k, unit):
                    bad.add((residue+unit) % modulus)
        # Even at phase zero the word can continue down another whole period.
        for digit in range(2-prev):
            visit((advance(k, digit, (-1)**j), digit, (j-1) % period,
                   (residue+digit*lucas[j]) % modulus))
    rejected = sorted(r for r in bad if r % 2 == 0)
    print("states, projected states", len(seen), len({v[:3] for v in seen}))
    print("missed even residues mod 480", rejected)
    print("projection mod 30", sorted({r % 30 for r in rejected}))
    assert not bad.intersection(range(10, 480, 30))
    assert not bad.intersection((32, 64, 128, 256))
    assert len(seen) == 821832
    print("All D = 10 mod 30 and D = 2^r for r >= 5 are covered.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    prove()
