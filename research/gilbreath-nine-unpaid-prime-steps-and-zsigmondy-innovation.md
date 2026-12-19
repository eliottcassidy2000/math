# Nine consecutive unpaid prime extensions, and a Zsigmondy-style innovation ledger

This follows the [actual seven-hole and nineteen-hole witnesses](https://github.com/eliottcassidy2000/math/blob/8e70bc050a7fc05b7bb7fd54a44f072c15acee50/research/gilbreath-seven-hole-branch-and-nineteen-hole-unpaid-witness.md) and [Euler's separate support/valuation ledgers](https://github.com/eliottcassidy2000/math/blob/a365e97d367b0ce7ae804c7e26c3349472bb8b10/research/euler-gilbreath-wheel-zsigmondy-support-and-multiplicity.md). Use anchor **50,283,155,537**; all listed positions below are offsets from it.

Start with the reflected seven-prime block (20,24,26,30,32,42,44). Successively adjoin the nearest prime on the indicated side:
```
offsets  +60, +14, 0, +62, -16, +72, -58, +80, +90
sides      R    L  L    R    L    R    L    R    R
holes      6    7 11   11   15   17   30   32   34
```
All nine sibling folds are exactly zero, so the original **height 3** survives every step. The entire expanded prime block runs from **50,283,155,479 to 50,283,155,627**. The next possible left and right payments are 1 and 4, respectively. This proves a run of at least nine somewhere, not that nine is maximal or that Gilbreath's first column fails.

| Stage | New least-divisor names on the wheel of 3 |
|---:|---|
| original | 5, 7 |
| 1 | 11, 66601 |
| 2 | none, despite one new hole |
| 3 | 17, 55343 |
| 4 | none; no new holes |
| 5 | 13 |
| 6 | 401 |
| 7 | 23, 113, 2083, 4639, 12917 |
| 8 | none, despite two new holes |
| 9 | 73, 137 |

Thus even among the nine unpaid steps, the shadow sometimes repeats, sometimes introduces names, and sometimes has no new input hole. The 2-to-6-to-7 branch can reuse a least divisor without reusing all the prime factors. For example in the independent original-oriented witness with anchor 60,186,223,423, the seventh hole (offset 42) has least divisor 5 already present, but its full factorization is 5·3331·3613703, with both larger primes genuinely new among the six holes.

## Exact cyclotomic comparison and its additive substitute

Given positive entries in an old set O, let L be their least common multiple. A new entry n contributes innovation
```
I(n;O) = lcm(L,n)/L = n/gcd(n,L).
```
It counts new valuation levels, not merely new prime names. For the exponential sequence u_j=a^j−b^j, with a>b positive and coprime, the innovation at index j is exactly the homogeneous cyclotomic value Φ_j(a,b). Indeed for every p not dividing ab, the first index at which p^e appears is the order of a/b modulo p^e. Thus v_p(u_j) counts levels whose first index divides j, and Möbius inversion gives v_p(Φ_j) as the count of levels first seen at j. At 2^6−1=63, I=3 even though the [Bang–Zsigmondy primitive-prime theorem](https://webhomes.maths.ed.ac.uk/~chris/papers/n_squared6.pdf#page=6) has its familiar exception there. The extra level is v₃=2, not a new prime. For a Fermat number F_n, every prime dividing it already has new order 2^(n+1); Zsigmondy gives no lower bound of two on the number of distinct divisor primes.

For distinct odd wheel holes, there is a different exact identity:
```
gcd(n,lcm(O)) = gcd(n,lcm( {|n-m|/2 : m in O} )).
```
Prime-by-prime, gcd commutes with lcm, and gcd(n,m)=gcd(n,|n-m|/2) because n is odd. **Every reused prime-power level can be read from the differences, without factoring any old hole.** In the 60-billion example at offset 42, the half-distances to the six old holes are 19,18,16,15,10,9. The gcd with their lcm is exactly 5, giving full innovation 12,037,244,693. Thus the wheel's 5 label is inherited, while the full comparison recognizes its new levels.

In particular, for an enclosing span H, an odd prime-power level greater than H/2 cannot be reused. If there are h old holes and no innovation at all, then n divides the lcm of the h half-distances, hence n ≤ (H/2)^h. Unlike Zsigmondy's theorem there is no special universal step number: the additive clock is the marked distance list. This bound constrains how a proposed fixed register can be compressed, but the nine-step witness demonstrates why valuation innovation cannot simply be charged as a Gilbreath payment.

## Reproducible primality and fold certificate

```python
from math import isqrt
p=50283155537
def prime(n):
    return n>1 and all(n%d for d in range(2,isqrt(n)+1))
def fold(a):
    r=[(b-c)//2 for c,b in zip(a,a[1:])]
    while len(r)>1:
        r=[abs(b-c) for c,b in zip(r,r[1:])]
    return r[0]
a=[20,24,26,30,32,42,44]
assert fold(a)==3
final=[-58,-16,0,14,20,24,26,30,32,42,44,60,62,72,80,90]
assert [d for d in range(-66,141,2) if prime(p+d)]==[-66,*final,140]
hs=[]
for d in [60,14,0,62,-16,72,-58,80,90]:
    if d<a[0]:
        assert d==max(q for q in [-66,*final] if q<a[0])
        a=[d,*a]
        sib=a[:-1]
    else:
        assert d==min(q for q in [*final,140] if q>a[-1])
        a=[*a,d]
        sib=a[1:]
    assert fold(sib)==0 and fold(a)==3
    hs.append(sum((p+x)%3!=0 and x not in a for x in range(a[0],a[-1]+1,2)))
assert a==final and hs==[6,7,11,11,15,17,30,32,34]
assert [fold([-66,*a[:-1]]),fold([*a[1:],140])]==[1,4]
```

Further archive transfers: [Collatz's marked primitive-order filter](../05-knowledge/results/collatz_stopping_zsigmondy_cycle_sieve_20261209/README.md) keeps order separate from first arrival; [the adjacent prime wheel and Rule 90](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md) preserves the two distinct divisor assignments before taking their XOR; [the integral S₆ matching repair](./gilbreath-six-wheel-holes-s6-incidence-and-unpaid-replay.md) distinguishes physical pair marks from their aggregate. None of these identifications asserts an equivalence between the open conjectures.
