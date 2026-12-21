# Unscaled seven-switch Gilbreath bank: all composite guards can be small

[Shannon's shared-guard CRT argument](https://github.com/eliottcassidy2000/math/blob/f83cf1b3a9060bb4fef23476e10f449ba81567ce/research/shannon-gilbreath-unscaled-simultaneous-dickson-shared-guards.md) forces the holes in each exact window, conditionally realizing all designated primes by Dickson. The [sharp-span palette (54,156)](https://github.com/eliottcassidy2000/math/blob/3ebe46d539f3edef999f477589d3f16f02611847/research/lagrange-gilbreath-seven-switch-minimum-palette-without-dilation.md) and the [best maximum-gap palette (78,132)](https://github.com/eliottcassidy2000/math/blob/ae611ec8cabd3b4cb504d83174c8e4f00fe2e143/research/hadamard-gilbreath-undilated-switch-bank-dickson.md) have a cheaper uniform cover:

| Gaps | Common fixed phases covering all common holes | Extra adjustable phases | Largest active guard |
| --- | --- | --- | --- |
| 54,156 | 92 phases covering 740 sites | 7 | 541 |
| 78,132 | 91 phases covering 752 sites | 7 | 523 |

The 128 windows have identical phase at every common guard and differ only at seven adjustable guard primes. **Seven is the exact minimum number of varying prime phases.** No guard exceeds half the span. We still presieve for admissibility at other primes; these are not composite guards. The composite assignment is exact, but getting the designated sites prime is still conditional on Dickson.

## Half-address receipt

Write the odd block start as 2y+1 and divide the offsets by two. The union U of desired half-addresses contains eight always-present pair boundaries, fourteen possible pair interiors, and the final endpoint. An odd prime p hits offset j exactly when j≡−y−1/2 mod p. Thus one chosen residue class of half-addresses per prime suffices.

First, walk through odd primes in increasing order and choose the least allowed residue class that covers the largest positive number of still-uncovered half-addresses outside U. Skip empty choices. The allowed residues are exactly those missing the *union* U, so the same phases work for all 128 windows. The receipt below covers all common holes by prime 487 or 479 respectively. Each window still has precisely seven holes in U, one from each interior pair. For the j-th pair pick an unused prime at which its two interior residues are distinct and each is different from every other U-site. Select the residue of whichever interior is unwanted. Those seven phases encode exactly the desired drill pattern; they do not disturb the common guards.

```python
from math import isqrt
def isprime(p):
    return p > 1 and all(p%d for d in range(2,isqrt(p)+1))
def receipt(a,b):
    D=(8*a+7*b)//2; S=(a+b)//2
    pairs=[(j*S+a//2,j*S+b//2) for j in range(7)]
    U={D,*range(0,8*S,S),*(z for ab in pairs for z in ab)}
    R=set(range(D+1))-U
    holes=len(R); use={}
    ps=[p for p in range(3,D+1,2) if isprime(p)]
    for p in ps:
        ban={z%p for z in U}
        classes=[set() for _ in range(p)]
        for z in R:
            if z%p not in ban: classes[z%p].add(z)
        t=max(range(p),key=lambda j: len(classes[j]))
        if classes[t]:
            use[p]=t; R-=classes[t]
        if not R: break
    assert not R
    count=len(use); last=max(use)
    slots=[]
    for x,y in pairs:
        for p in ps:
            if (p not in use and p not in slots and x%p!=y%p
                and all(z%p not in (x%p,y%p) for z in U-{x,y})):
                slots.append(p); break
        else:
            raise AssertionError
    for mask in range(128):
        want=U-{pair[1-((mask>>j)&1)] for j,pair in enumerate(pairs)}
        phases=use|{p:pairs[j][1-((mask>>j)&1)]%p
                    for j,p in enumerate(slots)}
        assert {z for z in range(D+1)
                if all(z%p!=t for p,t in phases.items())} == want
    return holes,count,last,slots
assert receipt(54,156)==(740,92,487,[491,499,503,509,521,523,541])
assert receipt(78,132)==(752,91,479,[487,491,499,503,509,521,523])
```

For simultaneous realization use 2,048 forms and the shared small-prime modulus for primes ≤2,048. For each unused prime in this range choose any phase missing U (these palettes have common wheel admissibility). CRT supplies a separate fixed translation for each of the 128 windows; only the seven advertised residues differ. Translate all windows with the same variable times that modulus and space them by adding fixed multiples of it. Every undesired site is always composite once starts are large; primes in the modulus miss all designated forms; any other prime is >2,048 and cannot exhaust the variable's classes. This is the exact admissibility input to Dickson. The active guard primes here already lie in that modulus, so no further guard enlarges it.

## Seven varying prime phases are necessary

The adjustable count is sharp even allowing arbitrarily large primes or a nonconstructive choice of phases. In the word that always takes the B interior, its seven unwanted interior offsets are j(A+B)+A for 0≤j<7. They are desired in other words, so a residue phase shared by the entire bank cannot guard any of them. A prime dividing two corresponding numbers must divide their difference (j−j')(A+B). For either palette A+B=210, every prime dividing such a difference also divides 210, since 1≤|j−j'|≤6. But each unwanted offset is congruent modulo every divisor of 210 to the final *desired* offset 7(A+B)+A. No such prime can be a legitimate guard. Thus that one word needs seven different varying prime phases. The construction realizes seven, proving exact minimality of the phase variation independently of the sizes or number of fixed guard primes.

More generally, for s independently switched pairs with tail A, this gives the exact lower bound s on varying guard primes whenever A+B is divisible by all primes ≤s−1. The full-B word isolates every one of its s holes. A matching upper bound follows whenever the desired union is wheel-admissible: guard all points outside that union in common phases (one sufficiently large prime per hole suffices), and use one additional large prime per interior pair. This result applies to common-presieve-plus-private-guards schemes; it is not a lower bound on the size of a set of primes that happens to be consecutive without such a certificate.

## Prior mechanisms reused

* [Tagged phase seam](https://github.com/eliottcassidy2000/math/blob/f83cf1b3a9060bb4fef23476e10f449ba81567ce/research/shannon-gilbreath-unscaled-simultaneous-dickson-shared-guards.md): one phase per prime is shared unless a named local choice requires changing it.
* [Exposed cut layers and labeled trades](https://github.com/eliottcassidy2000/math/blob/c855e748d18e8748aec0e2ec44657ff1b5d47582/research/weil-two-hidden-pairs-eventual-two-layer-optimum.md): keep the common support and identify just the coordinates that vary across the signed trade.
* [Reused local precision in Ye–Zhang](https://github.com/eliottcassidy2000/math/blob/dcfb70d0271f4ffcb2a450b107e5088f7631b7f0/research/weil-ye-zhang-log-derivative-ghost-digit-budget.md): the inactive slots need not be rebuilt for each branch. Here the seven varying slots are precisely the non-common residues of the CRT register.

The largest active prime and fixed-guard count are explicit upper bounds, not minimality statements, and give no unconditional occurrence or estimate on the prime-2 leading wall.
