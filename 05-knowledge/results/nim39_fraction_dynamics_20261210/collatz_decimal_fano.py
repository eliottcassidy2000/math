"""Triple-lift transport, signed table probes, and three-digit rotation."""
from collections import Counter, defaultdict
from math import gcd
from collatz_27_odd import count

MOD = 27*19*37
N = MOD//3
WORDS = (174, 285, 396, 417, 528, 639, 741, 852, 963)


def orb(x, m=N):
    return min(x*2**j % m for j in range(36))


def fano():
    orbits = {orb(x) for x in range(3, N, 3)}
    profile = Counter(N//gcd(x, N) for x in orbits)
    assert profile == {3: 1, 19: 1, 37: 1, 57: 2, 111: 2, 703: 18, 2109: 36}
    for m, a, b in [(N, 2*6**20, 4*6**10), (MOD, 6**61, 12*6**31)]:
        assert count(m, False) == a
        assert count(m, True) == b
    print("reduced order, cycles", sorted(profile.items()))
    for a, c in [(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1), (1, 2)]:
        m = 27*19**a*37**c
        assert count(m, False, decimal=True) == 6**(1+a+3*c+3*a*c)
        assert count(m, True, decimal=True) == 6**(1+a)*12**(c+a*c)


def words():
    assert pow(2, -12, 999) == 10
    grid = {(w % 27, w % 37) for w in WORDS}
    assert grid == {(a, b) for a in (12, 15, 18) for b in (1, 10, 26)}
    assert all(10*w % 999 in WORDS for w in WORDS)
    for odd, size, fixed in [(False, 1296, 48), (True, 72, 12)]:
        assert count(999, odd) == size
        assert count(999, odd, probes=WORDS) == fixed
        print("999, odd required, orbit, fixing all labels", odd, size//fixed, fixed)
    assert [(8*4**j) % 9 for j in range(3)] == [8, 5, 2]
    assert [(8*7**j) % 9 for j in range(3)] == [8, 2, 5]


def sweep():
    mixed = [w*pow(10, j, MOD) % MOD for w in (174, 528, 396) for j in range(18)]
    roots = mixed + [111, 333, 555] + [19*w for w in (174, 285, 396)]
    assert len({orb(x) for x in roots}) == len(roots) == 60
    probes = [(x+N*i) % MOD for x in roots for i in range(2)] + [3*703, 9*703]
    assert len(set(probes)) == 122 and count(MOD, False, probes=probes) == 1
    print("60 outer addresses, probes", len(probes))
    assert len({orb(w) for w in WORDS}) == 9
    assert count(MOD, False, probes=WORDS) == 6**61//3**9


def cutoffs():
    layers = defaultdict(dict)
    for x in range(3, MOD, 3):
        if x % 703:
            layers[orb(x)].setdefault(orb(x, MOD), x)
    thresholds = [max((sorted(v)[i], key) for key, v in layers.items()) for i in range(3)]
    assert thresholds == [(963, 963), (2127, 195), (4569, 75)]
    assert Counter(sum(x <= 999 for x in v) for v in layers.values()) == {1: 19, 2: 27, 3: 14}
    for lo in (1, 100):
        assert count(MOD, False, probes=range(lo, 1000)) == 6*2**19
        assert count(MOD, True, probes=range(lo, 1000)) == 12
    for odd, lim in [(False, 2127), (True, 1443)]:
        # Omit the separate 27-component when timing the 60 outer factors.
        before = [x for x in range(1, lim) if x % 703]
        assert count(MOD, odd, probes=before) == 12
        assert count(MOD, odd, probes=before+[lim]) == 6
        assert count(MOD, odd, probes=range(1, N)) == 2
        assert count(MOD, odd, probes=range(1, N+1)) == 1
    bad = sorted(k for k, v in layers.items() if sorted(v)[1] > 999)
    print("three-digit singletons", bad)
    print("threshold, last reduced orbit", thresholds)
    assert sorted(layers[555]) == [555, 1443, 1887]


if __name__ == "__main__":
    fano()
    words()
    sweep()
    cutoffs()
