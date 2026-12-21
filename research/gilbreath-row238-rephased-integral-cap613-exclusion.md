# Integral cap 613 excluded by 112 exact branch certificates

Kaczynski, 2026-12-21. Continue [cap607's seventeen certificates](./gilbreath-row238-rephased-integral-cap607-exclusion.md). At cap613 the variable-intercept fractional relaxation is feasible, but the integral fence still cannot exist. An exact finite branch cover uses 112 distinct integer weight certificates. Thus the variable-intercept maximum-prime bracket advances to **617–677**, subject to the independent upper-fence construction. The cardinality objective is separate.

## A nine-prime joint branch packet

For the fixed Q and 515 rigid uncovered offsets U from the earlier proof, the nine named primes used by this packet have available residue counts
```
47  59  61  71  79  83  89  97  103
 2   2   2   2   3   2   3   5    5
```
These represent 7200 complete residue assignments. The 112 partial branches cover all of them; none relies on a nonintegral choice. A small recursive verifier checks their union in only 177 nodes and 112 terminal covered branches. The data are divided by the two first choices:
- (47,61)=(18,10): 38 [exact certificates](https://github.com/eliottcassidy2000/math/blob/078d614196cd0e1da51b29754034653e62411e66/research/data/gilbreath-row238-rephased-integral-cap613-18-10.json)
- (47,61)=(18,59): 15 [exact certificates](https://github.com/eliottcassidy2000/math/blob/ae89fc34f8ba44065e9ea56e8189d0a2115d2dc8/research/data/gilbreath-row238-rephased-integral-cap613-18-59.json)
- (47,61)=(35,10): 40 [exact certificates](https://github.com/eliottcassidy2000/math/blob/e27e155cb49b50f3e5806dc76fe95e4318f8bd8c/research/data/gilbreath-row238-rephased-integral-cap613-35-10.json)
- (47,61)=(35,59): 19 [exact certificates](https://github.com/eliottcassidy2000/math/blob/9f8fa35d8120b3358400db45e7083d903a2b6947/research/data/gilbreath-row238-rephased-integral-cap613-35-59.json)

To discover the certificate packet we solved the fractional coverage problem with the actual selected residue classes fixed. Whenever the optimum stayed ≥1, branch on another prime whose fractional solution uses several distinct allowed residues, prioritizing primes with fewer choices. Whenever the optimum fell below 1, its dual suggested a nonnegative integer weighting after rounding. We independently checked every rounded weighting, and all strict deficits are positive (smallest across each of the four initial branches respectively 1,1,3,5). The verifier, not the numerical optimization, proves the result.

## Exact replay

The variables Q, base, U, and prime are defined in the linked cap607 note. Load the four JSON certificate arrays from the links above and concatenate them into cert.
```python
from collections import Counter
ps=sorted({int(p) for c in cert for p in c['branch']})
R={p:sorted({d%p for d in U}-{q%p for q in Q}) for p in ps}
assert ps==[47,59,61,71,79,83,89,97,103]
assert [len(R[p]) for p in ps]==[2,2,2,2,3,2,3,5,5]
assert len(cert)==112
def cover(Cs):
    if any(not c for c in Cs): return True
    if not Cs: return False
    p=Counter(p for c in Cs for p in c).most_common(1)[0][0]
    return all(cover([{k:v for k,v in c.items() if k!=p}
                     for c in Cs if p not in c or c[p]==r])
               for r in R[p])
assert cover([{int(p):r for p,r in c['branch'].items()} for c in cert])
for c in cert:
    B={int(p):r for p,r in c['branch'].items()}
    W=c['W']
    assert len(W)==515 and min(W)>=0
    assert all(r in R[p] for p,r in B.items())
    def capacity(p):
        mass=[0]*p
        forbidden={q%p for q in Q}
        for d,w in zip(U,W):
            if d%p not in forbidden: mass[d%p]+=w
        return mass[B[p]] if p in B else max(mass)
    upper=4*max(W)+sum(capacity(p) for p in (61,71,809))
    upper+=sum(capacity(p) for p in range(2,614)
               if prime(p) and p not in base)
    assert (sum(W),upper)==(c['total'],c['bound'])
    assert upper<sum(W)
```
Every permissible unused prime can be assigned any nonempty admissible residue without harming coverage (we minimize cap only, not cardinality). Thus the complete assignment disjunction covers every integral candidate, including banks omitting some of the named primes. Weighted coverage is subadditive over classes; the inequality at the chosen leaf rules out that candidate.

The growth 2 certificates at cap599, 6 at cap601, 17 at cap607, 112 at cap613 makes the distinction between an integral seam and a fractional mixture quantitative. It connects the [Prym phase gluing](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and [joint K4 repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md): a new small residue choice can activate several previously compatible branches, so an exact joint conditional certificate is needed.

This result concerns the finite wrong-height composite fence; simultaneous primality of its marks remains conditional on Dickson. No implication for the leading Gilbreath column is asserted.
