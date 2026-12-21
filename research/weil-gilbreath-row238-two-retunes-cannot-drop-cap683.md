# Sparse retuning barrier for the rephased row-238 fence

The two [Heraclitus](https://github.com/eliottcassidy2000/math/blob/8e60b17f5f2a326647bfd643ba6f573c099a89ae/research/heraclitus-gilbreath-row238-integer-rephased-fence-cap683.md) and [Euclid](https://github.com/eliottcassidy2000/math/blob/bf3a69aab901112b13ff484b4ad2fdd1efae77cf/research/euclid-gilbreath-row238-rephased-integer-fence-cap683.md) banks both attain 112 paid classes with maximum prime 683. But deleting 683 leaves six unprotected offsets in Heraclitus's bank and five in Euclid's, before the four freely repointed large singleton guards. **No retuning of at most two remaining small primes reduces either count**, even allowing the three existing nonsingleton guards (61, 71 and 809) to change. Consequently neither bank can reach cap 677 by deleting 683 and retuning at most two more residues.

The older [Euler cap-691 fence](https://github.com/eliottcassidy2000/math/blob/c6e39335709f89c993e0b5c5099b5a36280387c9/research/euler-gilbreath-row238-variable-intercept-fence-cap691.md) is similarly protected locally. Deleting any one of its 113 paid rows and retuning at most one remaining small prime never leaves at most four holes. Exactly seven paid rows have one private hole before allowing the four singleton guards. Dropping any of those seven still leaves at least five holes after up to two retunings.

| Bank | Deleted paid prime | Holes immediately after deletion | Minimum after ≤2 retunings |
|---|---|---|---|
| Euler 691 | 421, 521, 557, 563, 673, 683 or 691 | The old four, plus respectively 1768, 2658, 2070, 1236, 1066, 2346 or 2650 | 5 in each case |
| Heraclitus 683 | 683 | 120, 1176, 1486, 2058, 2440, 4176 | 6 |
| Euclid 683 | 683 | 1380, 2452, 2658, 2856, 3546 | 5 |

These are exact local obstructions, not global cap exclusions. In particular the successful Heraclitus bank changes 96 of the 112 retained paid rows relative to Euler's cap-691 bank. The size of that particular move is not a lower bound.

Correction: Euler spotted that the original Euclid row used the wrong bank. The table now uses Euclid's pinned phases; the cap-677 obstruction is unchanged.

## Exact reduction and replay

Fix the 515 rigid holes U and the 240 marked offsets Q from the cited source. For a given bank let C count coverage by nonsingleton channels after removing one paid row; do not count the four free large singleton guards. Each new residue must avoid Q. Classes that hit no element of U can be omitted in a search for improvement, since replacing a row by an empty class can only remove coverage, and leaving that row unchanged weakly dominates doing so.

**First-move lemma.** In any set of switches that improves upon the initial hole count, at least one switch adds a hit to an initial hole. Otherwise no initial hole is repaired at all, and all of them survive. Changes in distinct primes commute, so that move can be checked first. This is not a greedy lemma: the second move ranges over *all* other primes and all admissible nonempty classes. The first move need not itself decrease the number of holes.

The change in the number of holes is exactly the number of former members with C=1 minus the number of new members with C=0. The two lists are disjoint because they are distinct residues at the same prime. After applying a first switch, evaluate the same expression for each second switch using the updated counts. Here is the exact replay, using the published arrays verbatim. Bind U and Q as in the Euler report and pass the paid rows together with the first three rows of flex; use each bank's own flex.

```python
from collections import Counter, defaultdict

def replay(U, Q, bank, omitted, budget):
    old = dict(bank)
    del old[omitted]
    options = {}
    for p, r in old.items():
        forbidden = {q % p for q in Q}
        groups = defaultdict(list)
        for u in U:
            if u % p not in forbidden:
                groups[u % p].append(u)
        groups.setdefault(r, [])
        options[p] = groups

    C = Counter(u for p, r in old.items() for u in options[p][r])
    H = {u for u in U if not C[u]}
    def delta(p, r, D):
        return (sum(D[u] == 1 for u in options[p][old[p]])
                - sum(D[u] == 0 for u in options[p][r]))

    best = len(H)
    if budget == 0:
        return best
    for p, g in options.items():
        for r in {u % p for u in H}.intersection(g):
            assert r != old[p]
            h = len(H) + delta(p, r, C)
            best = min(h, best)
            if budget == 1:
                continue
            D = C.copy()
            D.subtract(options[p][old[p]])
            D.update(g[r])
            for q, j in options.items():
                if q == p:
                    continue
                for s, sites in j.items():
                    if s != old[q] and sites:
                        best = min(best, h + delta(q, s, D))
    return best

# With each bank's small flex rows attached:
# assert all(replay(U,Q,euler,p,1) > 4 for p,r in euler_paid)
# assert all(replay(U,Q,euler,p,2) == 5
#            for p in [421,521,557,563,673,683,691])
# assert replay(U,Q,heraclitus,683,2) == 6
# assert replay(U,Q,euclid,683,2) == 5
```

Archive comparisons: the [fractional threshold](https://github.com/eliottcassidy2000/math/blob/1f1bbbd88a42011979428671689ad05d58d48f4a/research/gilbreath-row238-prime-fence-exact-fractional-thresholds.md) is a global linear bound, unlike this integer neighborhood result; the [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) separates feasibility from agreement of local repairs; the [Petersen joint seam test](https://github.com/eliottcassidy2000/math/blob/94ecbf37081fc05051883b0a649203d2ada1726d/research/paley-nine-joint-seams-and-six-comparison-guard-budgets.md) is a graph example of the same private-versus-joint repair question. An actual row-238 consecutive-prime realization is not certified.
