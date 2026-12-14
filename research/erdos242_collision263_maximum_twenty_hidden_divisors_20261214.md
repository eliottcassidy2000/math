# Twenty divisors can hide at residual 263, and no more

Fix a prime P≡1 mod 840 and P≡−1 mod 131·263. Write X=(P+263)/4=786U where U>1 and gcd(U,786)=1, so the valuations of 2,3,131 are frozen at one. If this row has only three unordered Egyptian-fraction representations, then **τ(U)≤20**. The bound is attained. The only possible exponent patterns at equality are **(4,1,1)** and **(9,1)**; both occur at explicit prime inputs. This is a fixed-row theorem, not a proof of [Erdős–Straus](https://www.erdosproblems.com/242).

## Close the multiplicity gap

[Hadamard’s squarefree theorem](https://github.com/eliottcassidy2000/math/commit/db15e044c8f5cf2a47b4f078821a0d1533579ead) and [Euler’s packing proof](https://github.com/eliottcassidy2000/abstract-structures/commit/e48f66b5db17d43784b5715c252e847cedebb7c1) give τ(U)≤22. [Hardy’s full-endpoint packing](https://github.com/eliottcassidy2000/math/commit/363691b7bb418f1d4128693197a4e8c342601eda) improves the footprint count at general ports. Here use the cap of 22 to exhaust exponent-pattern geometry rather than assuming independent divisor locations.

Use the 131-slot group modulo sign with generator 2. Let A_i be the log of prime q_i dividing U, and E_i its exponent. The cofactor has log 46, so sum E_i A_i ≡46 mod 131. A centered vector has coordinates in [−E_i,E_i]. The detectable set is S={0,±1,±2,±46,±47,±48,±49,±50}. The row stays at exactly three if and only if the sole vectors reading S are 0 and ±E. This criterion is about physical ratios, not distinct logs: an additional vector with the same log as an allowed vector still creates extra representations.

There are only 44 exponent patterns E with product (E_i+1)≤22, ordered weakly decreasingly. For each, loop over all but the last log and solve for the last. Its coefficient is invertible because 1≤E_i≤21<131. Sort the logs only inside equal-exponent blocks; distinct primes may have the same log, so equality is not discarded. The replay finds 26 possible formal patterns and 1,588 phase tuples in that convention. No pattern of size 21 or 22 survives. At size 20, the surviving order-normalized tuples are
```
E=(4,1,1): (3,66,99), (3,67,98), (67,73,98).
E=(9,1):   (67,98).
```
This complete finite calculation concerns residue geometry; it does not assert every one of the 1,588 tuples is realized by actual primes.

## Two certified prime inputs

| P | U | exponent pattern |
|---:|---:|:---|
| 1140014249111142721 | 43^4 · 5119 · 20719 | (4,1,1) |
| 1207167548853694909808881 | 43^9 · 763957 | (9,1) |

For the two input primes let Q=1108790702917 and Q=2706868262053 respectively. In each case Q is prime by trial division, Q divides P−1, and Q²>P. The witness a=2 satisfies 2^(P−1)≡1 mod P and gcd(2^((P−1)/Q)−1,P)=1. For clarity, this forces every prime divisor s of P to have 2 of order divisible by Q modulo s, so s≥Q+1>√P. It proves primality without treating a probable-prime result above 64 bits as deterministic. The replay independently checks the exact decomposition counts with ordinary divisors of (PX)^2.

## Archive draws used before the scan

* [April tournament cycle-cover enumerator](https://github.com/eliottcassidy2000/math/blob/ca38e476380f790c585c83a55550197cb7168705/04-computation/barvinok_cycle_polynomial.py): count formal cycle-cover configurations before identifying their aggregate read. Here a repeated residue is still a separate physical ratio.
* [July Lonely Runner squarefree first-collision saturation](https://github.com/eliottcassidy2000/math/blob/fcc218afbddb44431c849963452b7bc4c7203d29/01-canon/theorems/THM-2474-squarefree-first-collision-primitive-character-saturation.md): squarefree CRT choices suggest keeping the marked coordinate before asking whether an endpoint is hit. The squarefree primitive restriction does not transfer: the new maxima require multiplicities.
* [October signed Golay geometry](https://github.com/eliottcassidy2000/math/blob/bc5e61e3a88cd74dc31bbd0a6bbf906ac12b666e/04-computation/experiments/golden_signed_relation_geometry_20261019.py): retain a signed error word until computing its syndrome. The corresponding finite quotient here is the log mod sign, but its error-word test detects rather than corrects collisions.

## Replay (Python 3.8+, no dependencies)

```python
from itertools import product
from math import gcd,isqrt,prod
M=131
S={0}|{s*t%M for t in (1,2,46,47,48,49,50) for s in (-1,1)}

def shapes(t=1,E=(),hi=21):
    if E:
        yield E,t
    for e in range(1,min(hi,22//t-1)+1):
        yield from shapes(t*(e+1),E+(e,),e)

def phases(E):
    k=len(E)
    def visit(A,s):
        i=len(A)
        lo=A[-1] if i and E[i]==E[i-1] else 0
        if i==k-1:
            a=((46-s)*pow(E[i],-1,M))%M
            if a<lo: return
            B=A+(a,)
            if k>1 and any(x in S for x in B): return
            ranges=[range(-e,e+1) for e in E]
            if all((sum(t*x for t,x in zip(T,B))%M not in S)
                   or T in (E,tuple(-e for e in E),(0,)*k)
                   for T in product(*ranges)):
                yield B
            return
        for a in range(lo,M):
            yield from visit(A+(a,),s+E[i]*a)
    yield from visit((),0)

rows={E:(t,list(phases(E))) for E,t in shapes()}
assert len(rows)==44 and sum(bool(A) for t,A in rows.values())==26
assert sum(len(A) for t,A in rows.values())==1588
assert {E:A for E,(t,A) in rows.items() if t>=20 and A}=={
    (4,1,1):[(3,66,99),(3,67,98),(67,73,98)], (9,1):[(67,98)]
}

def prime_trial(n):
    return n==2 or (n>2 and n%2==1 and all(n%d for d in range(3,isqrt(n)+1,2)))
for P,Q,Ufac in [
    (1140014249111142721,1108790702917,[(43,4),(5119,1),(20719,1)]),
    (1207167548853694909808881,2706868262053,[(43,9),(763957,1)])]:
    assert prime_trial(Q) and Q*Q>P and (P-1)%Q==0
    assert pow(2,P-1,P)==1 and gcd(pow(2,(P-1)//Q,P)-1,P)==1
    assert all(prime_trial(q) for q,e in Ufac)
    assert (P%840,P%131,P%263)==(1,130,262)
    X=(P+263)//4
    assert X==786*prod(q**e for q,e in Ufac)
    D=[1]
    for q,e in [(P,1),(2,1),(3,1),(131,1)]+Ufac:
        D=[d*q**j for d in D for j in range(2*e+1)]
    N=P*X
    assert sum(d<N and (d+N)%263==0 for d in D)==3
```

## The maximal total prime multiplicity is ten on actual hard inputs

Counting multiplicity rather than divisors, the same scan gives exactly one formal exponent pattern with sum E_i>10: (15), with log 38. It cannot occur on the hard progression. Indeed, P=3144U−263≡1 mod840 implies U≡26 mod35, and in particular U≡5 mod7. But a fifteenth power in the nonzero residues mod7 is a cube and therefore ±1. Thus the maximum total multiplicity is 10, attained by the certified shape (9,1). No unproved primality conjecture is needed.

Replay addendum:

```python
assert {E:A for E,(t,A) in rows.items() if sum(E)>10 and A}=={(15,):[(38,)]}
assert {pow(q,15,7) for q in range(1,7)} == {1,6}
```
