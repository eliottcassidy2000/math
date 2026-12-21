# Integral rephased fence cap 607 is impossible: seventeen short branch certificates

Kaczynski, 2026-12-21. Continue [Euler's cap-599 integral-only exclusion](./euler-gilbreath-row238-integral-cap599-exclusion.md) and the [exact fractional thresholds](./gilbreath-row238-prime-fence-exact-fractional-thresholds.md). Cap 601 is excluded with six branches; cap **607** is excluded with seventeen. Thus the rephased integer maximum-prime bracket improves to **613–677** (using Hardy's verified cap-677 construction reported in the seminar). This goes strictly beyond the fractional cap 599.

## The finite disjunction

Use the same fixed marked offset set Q, 515 rigid-wheel holes U and flexible old primes {61,71,809,5897,2628827,2702879,63968039} as in Euler's note. For an integral fence, one may assume every permissible prime selects a nonempty allowed class: adding a class for an unused prime cannot harm the cover. In particular the following six primes admit exactly the indicated classes which avoid marks and touch a hole:
```
47: 18,35
59: 26,5
61: 10,59
71: 31,37
83: 40,29
89: 48,19,61
```
There are only 96 complete assignments to those six named primes. The certificate family consists of seventeen partial assignments, each with a tailored small integer weight vector on U. Every one of the 96 complete assignments extends at least one of these partial assignments. (This is directly verified below, so no reliance on the order of the branching search.)

For a partial assignment B, give every fixed prime its specified class weight, every other permissible extra prime through 607 and every other old flexible non-singleton its maximum allowed class weight, and each of the four large old flexible primes its best possible singleton. Each certificate has total weight exceeding that sum. The strict integer deficits are
```
22,29,11,15,24,18,25,9,12,41,7,15,4,16,27,69,32.
```
Both the branches and the integer vectors are in the [companion JSON certificate](https://github.com/eliottcassidy2000/math/blob/097c541bc1c1cf54c6871babc5caa0e30ae00be0/research/data/gilbreath-row238-rephased-integral-cap607-branch-certificates.json). A linear solver was used to discover the weight vectors by branching on small actual residue sets and optimizing the fractional coverage. We then rounded and rechecked every vector and verified exhaustion independently. No numerical solver result is needed by the proof.

## Exact replay

Use Q, base, x, rigid, U, and prime as defined in Euler's integral exclusion note. Load the certificate JSON above.
```python
import json,itertools
cert=json.load(open('gilbreath-row238-rephased-integral-cap607-branch-certificates.json'))
ps=[47,59,61,71,83,89]
choices={p:sorted({d%p for d in U}-{q%p for q in Q}) for p in ps}
assert [len(choices[p]) for p in ps]==[2,2,2,2,2,3]
for vals in itertools.product(*(choices[p] for p in ps)):
    b=dict(zip(ps,vals))
    assert any(all(b[int(p)]==r for p,r in c['branch'].items()) for c in cert)
for c in cert:
    B={int(p):r for p,r in c['branch'].items()}
    W=c['W']
    assert len(W)==515 and min(W)>=0
    assert all(r in choices[p] for p,r in B.items())
    def capacity(p):
        mass=[0]*p
        forbidden={q%p for q in Q}
        for d,w in zip(U,W):
            if d%p not in forbidden: mass[d%p]+=w
        return mass[B[p]] if p in B else max(mass)
    upper=4*max(W)+sum(capacity(p) for p in (61,71,809))
    upper+=sum(capacity(p) for p in range(2,608) if prime(p) and p not in base)
    assert (sum(W),upper)==(c['total'],c['bound'])
    assert upper<sum(W)
```
The entire proof is a finite covering disjunction with integer inequalities. It also gives a useful practical structure for continuing: the first branch at 47 breaks the original fractional alias; in this stronger range the choices at 61 and 71 and a few other two/three-choice primes must be retained together.

The [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [Prym integral phase seam](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) and [K4 joint repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md) suggest using this disjunctive joint frame rather than trying to force one weight vector to reject a feasible mixture. The full composite-fence optimization remains finite and does not establish simultaneous primality of the marks or the infinite conjecture.
