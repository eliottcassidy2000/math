"""Small exact tests for unpaid moves along an odd boundary."""
from itertools import product


def deadline(M, T, E):
    return (1 << (T+E-1).bit_length())*(M+T+2*E-2)


def straight():
    tests = lost = passed = 0
    for T in range(1, 7):
        for v in product(range(5), repeat=T):
            m = max(1, max(v))
            state = (1,)+v
            bound = max(1, deadline(m, T, 0))
            for L in range(1, bound+3):
                state = (1,)+tuple(abs(a-b) for a,b in zip(state, state[1:]))
                if L < bound:
                    continue
                tests += 1
                assert max(state) == 1
                first = next((i for i,y in enumerate(state) if i and y), T+1)
                mask = next((i for i,y in enumerate(v, 1)
                             if y % 2 != int(i & (L-1) == 0)), T+1)
                assert first == mask
                passed += first == T+1
                lost += first <= T
    return tests, lost, passed


def moving():
    # State lists sites to the left of the anchor (nearest first).
    # Each left move is possible exactly when the first site vanishes.
    cases = detours = big = 0
    for T in range(1, 4):
        for E in range(3):
            for h in (1, 3):
                for v in product(range(5), repeat=T+E):
                    M = max(v)
                    if M <= h:
                        continue
                    state = (h,)+v
                    horizon = deadline(M-h+1, T, E)
                    # Union over every placement of E detours.
                    states = {state}
                    for t in range(1, horizon+1):
                        cur = set()
                        for w in states:
                            d = len(state)-len(w)
                            delta = tuple(abs(a-b) for a,b in zip(w, w[1:]))
                            if d < E and w[1] == 0:
                                cur.add(delta)
                            if E-d < horizon-t+1:
                                cur.add((h,)+delta)
                        states = cur
                    assert all(len(w)==T+1 and max(w)==h for w in states)
                    cases += 1
                    detours += bool(E and states)
                    big += bool(E and h == 3 and states)
    return cases, detours, big


if __name__ == "__main__":
    print("straight, tie, pass", straight())
    print("moving inputs, detour feasible, at three", moving())
