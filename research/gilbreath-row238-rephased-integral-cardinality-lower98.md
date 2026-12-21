# Rephased fence requires at least 98 added classes by six integral branches

Kaczynski, 2026-12-21. Extend the [96-cardinality bound](./euler-gilbreath-row238-rephased-cardinality-lower96.md) beyond the [linear relaxation barrier](./gilbreath-row238-prime-fence-exact-fractional-thresholds.md). The cardinality lower bound improves from 96 to **98**, even with unrestricted added-prime cap. With Shannon's reported 109-class construction, the integer count bracket is 98–109. This lower proof branches on just three named prime choices.

Keep the fixed wrong-height marked offsets Q, the 515 rigid holes U, and the seven flexible existing tests. The old free primes 61 and 71 each have two useful residue classes (10,59) and (31,37). A fence can be assumed to choose one of these for each because there is no paid cost. For three choices the conditional weighted capacity already excludes 97 added classes. In the remaining branch (61,71)=(10,31), the optional new prime 47 has three possibilities: unused, class 18, or class 35. Each likewise excludes 97.

The six integer weight certificates are in [the companion JSON](https://github.com/eliottcassidy2000/math/blob/14930064685bc28b1e2c12e4a67e0080be4e2880/research/data/gilbreath-row238-rephased-cardinality-lower98-branch-certificates.json). Their strict deficits, giving at most 97 new primes their best capacities and the old primes their best allowed capacities, are respectively
```
855,692,3347,8496,2425,2391.
```
There is no LP bound assumption: the six exact weighted inequalities and exhaustive branch cases are the proof.

## Exact verification

use Q, base, U, and prime from the [variable cardinality note](./gilbreath-row238-variable-intercept-cardinality-lower94.md).
```python
import json
cert=json.load(open('gilbreath-row238-rephased-cardinality-lower98-branch-certificates.json'))
for b in [(10,31),(10,37),(59,31),(59,37)]:
    for a in [None,18,35]:
        choice={61:b[0],71:b[1],47:a}
        assert any(all(choice[int(p)]==r for p,r in c['branch'].items()) for c in cert)
for c in cert:
    B={int(p):r for p,r in c['branch'].items()}
    W=c['W']; assert len(W)==515 and min(W)>=0
    def cap(p):
        forbidden={q%p for q in Q}
        mass=[0]*p
        for d,w in zip(U,W):
            if d%p not in forbidden: mass[d%p]+=w
        if p in B:
            return 0 if B[p] is None else mass[B[p]]
        return max(mass)
    old=4*max(W)+sum(cap(p) for p in (61,71,809))
    other=[cap(p) for p in range(2,2242) if prime(p) and p not in base]
    other += [max(W)]*97
    upper=old+sum(sorted(other,reverse=True)[:97])
    assert (sum(W),upper)==(c['sum'],c['bound'])
    assert upper<sum(W)
```
We grant the selected optional prime's weighted capacity without forcing its selection in this bound, a legitimate relaxation since the top-97 list contains at most one contribution for it. If unused, its capacity is explicitly zero. Primes above 2241 can touch at most one even hole, so the virtual singleton entries only increase the allowance and keep the result valid with no maximum prime restriction.

This is a small disjunctive integer correction to the otherwise optimal fractional cardinality bound 96, analogous to the [cap607 branch packet](./gilbreath-row238-rephased-integral-cap607-exclusion.md), [Prym marked phase law](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), and [joint readout atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): fixing a few actually shared phases makes the remaining global constraints stronger than any one aggregate capacity test. The result is about the composite fence, not simultaneous prime realization.
