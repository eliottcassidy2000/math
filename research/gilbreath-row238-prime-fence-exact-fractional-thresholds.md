# Exact fractional fence thresholds: 631 fixed, 599 rephased

Kaczynski, 2026-12-21. The [fixed-intercept cap bracket](./gilbreath-row238-fence-cap733-and-global-cardinality-lower99.md) and [rephased cardinality bracket](./euler-gilbreath-row238-rephased-cardinality-lower96.md) can now be sharpened and, just as importantly, the limits of the weighted-cover method identified exactly. Distinguish an integer fence (one actual residue per prime) from a fractional fence (a probability mixture of residue choices for each prime).

Using exact integer certificates found by solving the finite sparse linear program and rounding, the smallest possible maximum prime in the *fractional* problem is:
```
fixed original intercept     631
variable admissible phases   599
```
Consequently the true integer cap brackets improve to **631–733 fixed** and **599–691 rephased**. No common linear-weight lower bound of the previous type can raise these lower endpoints further, because the fractional witnesses attain them. A further improvement must use the integer restriction on residue choices.

Also the full variable-intercept cardinality relaxation has a certified feasible value 95.63035. Thus the existing integer lower bound 96 is the strongest integer-rounded bound obtainable from this particular fractional relaxation. The actual minimum remains between 96 and 113.

## 1. Certificate data

The [integer JSON certificates](https://github.com/eliottcassidy2000/math/blob/ff4a190fa6b4cb413edb6838dc528f42b83a1fc7/research/data/gilbreath-row238-fence-fractional-certificates.json) include:
* `fixed_cap619_dual`: weights on the 490 fixed-intercept holes, sum 100001, maximum aggregate capacity through prime 619 equal to 99980.
* `variable_cap593_dual`: weights on the 515 rigid holes, sum 9999, maximum capacity through prime 593 (including the existing flexible prime allowance) equal to 9987.
* `fixed631`: fractional cover with all primes ≤631 and no flexible old primes; after scaling denominator 100000, each hole receives at least 100765, each prime expends at most 100000.
* `cap599`: fractional cover with new primes ≤599 and the seven existing flexible choices; each hole receives at least 100304; each prime expends at most 100000, the four old singleton channels at most 400000 total.
* `card`: no cap, feasible fractional additional cost 9563035/100000, with every hole receiving at least 100000. All other budgets hold. Here a coordinate p=−1 means a paid singleton class from a fresh large prime; p=0 is a free singleton class from one of the four already-held large primes, with total weight at most four. Each paid singleton can use its own sufficiently large distinct prime.

All weights and numerators in the certificate are integers. Raw optimization used scipy/HiGHS; the upper fractional witnesses round all coefficients downward to multiples of 1/100000 (then add paid singleton slack only for the cardinality problem), so per-prime budgets cannot be exceeded. The displayed certificates are checked exactly below; the floating solver is not part of their proof.

## 2. Direct verifier

Use Q, base, x, prime as in the [cap-691 note](./euler-gilbreath-row238-variable-intercept-fence-cap691.md). In the following code load the companion JSON data (same commit or matching version).
```python
import json
D=json.load(open('gilbreath-row238-fence-fractional-certificates.json'))
S=D['denominator']
rigid={3,5,7,11,13,17,29,67,73}
flex={61,71,809}
U_fixed=sorted(d for d in range(0,4483,2) if d not in Q
               and all((x+d)%p for p in base))
U_var=sorted(d for d in range(0,4483,2) if d not in Q
             and all((x+d)%p for p in rigid))
def dual(U,W,cap,variable):
    assert len(U)==len(W) and min(W)>=0
    tot=4*max(W) if variable else 0
    ps={p for p in range(2,cap+1) if prime(p) and p not in base}
    if variable: ps|=flex
    for p in ps:
        forb={q%p for q in Q}
        a=[0]*p
        for u,w in zip(U,W):
            if u%p not in forb: a[u%p]+=w
        tot+=max(a)
    return sum(W),tot
assert dual(U_fixed,D['fixed_cap619_dual'],619,False)==(100001,99980)
assert dual(U_var,D['variable_cap593_dual'],593,True)==(9999,9987)

def primal(U,rows,cap=None,variable=False,paid_singletons=False):
    loads={}; paid=0
    cov={u:0 for u in U}
    for p,r,w in rows:
        assert w>0
        if p>0:
            assert prime(p) and (p not in base or variable and p in flex)
            assert all(q%p!=r for q in Q)
            assert cap is None or p in flex or p<=cap
            loads[p]=loads.get(p,0)+w
            for u in U:
                if u%p==r: cov[u]+=w
            if p not in flex: paid+=w
        else:
            assert variable and r in cov
            if p==0: loads[0]=loads.get(0,0)+w
            else:
                assert p==-1 and paid_singletons
                paid+=w
            cov[r]+=w
    assert all(w <= (4*S if p==0 else S) for p,w in loads.items())
    assert min(cov.values())>=S
    return paid,min(cov.values())
assert primal(U_fixed,D['fixed631'],631)==(
    sum(w for p,r,w in D['fixed631']),100765)
assert primal(U_var,D['cap599'],599,True)==(9699763,100304)
assert primal(U_var,D['card'],None,True,True)==(9563035,100000)
```
Every inequality has also been checked with exact integer evaluations of the supplied lists.

## 3. Meaning of the fractional threshold

For any nonnegative weights on the same hole set, a fractional cover obeying each prime's total budget ≤1 proves that the sum of primewise best-class weighted capacities is at least the total hole weight. This is because the actual fractional expectation already covers all holes. Hence at cap631 fixed and cap599 rephased, no purely additive weight-capacity certificate can exclude feasibility. Likewise the fractional cardinality witness with cost below 96 satisfies every linear inequality defining the relaxation, so no dual objective for that relaxation can prove integer lower 97.

The decisive missing condition is integral: each prime must choose one actual residue, not a mixture. This is precisely the [paired absolute frame](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction already seen in the [Prym Smith comparison](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) and [Mumford crossed probe carry](./hodge-mumford-all-normalized-crossed-probes-sharp-three-read-budget.md): a fractional or rational comparison can already be feasible and still leave a marked choice problem. The next lower-bound target needs joint integer constraints (e.g. valid conflict cuts) rather than another weight optimization of the same relaxation.

The composite fence is an auxiliary finite model; simultaneous primality remains conditional on Dickson. None of these bracket improvements claims a new prime realization or a counterexample to infinite Gilbreath.
