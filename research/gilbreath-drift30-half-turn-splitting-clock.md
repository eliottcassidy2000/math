# A half-turn improves the splitting-prime clock for actual affine endpoints

Use the fixed minimum-height drift-30 tape with (u,v,h,mask)=(18,523272,30,23) from the [initial-height proof](https://github.com/eliottcassidy2000/math/blob/40e52ee362df4fcd5e08e0f1991f3e513bb5c1ac/research/gilbreath-affine-drift30-global-initial-height.md). In the [endpoint splitting clock](https://github.com/eliottcassidy2000/math/blob/ec13a9afde23dd1966fe1c357059c5ebd0720cbd/research/fermat-gilbreath-affine-prime-endpoints-splitting-clock.md) the phase-r polynomial is

    F_r(t) = A+4ht²+(B−4h+rh)t+s_r,
    B=2093160,
    (s_0,...,s_7)=(0,523272,1046544,1569816,1569834,2093106,2093124,2093142).

This tape has the *polynomial identity* F_6(t)=F_2(t+1/2), at every A, because s_6−s_2=B/2. Let p not divide 2h, with p<A. If the phase-2 discriminant is a square mod p (including zero), then at most (p−1)/2 complete blocks can have all prescribed endpoints prime. It is not necessary that those endpoints be consecutive primes.

Proof: a modular root z of F_2 gives two forbidden times, z and z−1/2 mod p, in the union of the phase-2 and phase-6 reads. They are spaced (p−1)/2 and (p+1)/2 around the p-cycle. So any interval of (p+1)/2 consecutive block indices contains a forbidden time. At a nonnegative index all endpoints exceed p, hence such an endpoint is composite. The exact test is the largest gap of the union of all the retained roots for a translated block interval, or the first nonnegative root for a prefix. A double root gives exactly two marked times in this pair, so the window-length bound is sharp if its placement is free, even though other phases may veto it earlier.

Under Dirichlet GRH, the new asymptotic upper bound is

$$
L \le (1/2+o(1))(\log A)^2
$$

for complete blocks on this fixed tape. Apply [Lamzouri–Li–Soundararajan, Theorem 1.4](https://arxiv.org/abs/1309.3595) to the kernel of the quadratic character of the phase-2 discriminant, using a modulus containing 2h and all factors of the discriminant. For large A the discriminant is negative, so this character has index two; the modulus has log-size log A+O(1). The resulting splitting p is at most (1+o(1))log² A and hence is less than A. Halve its clock by the preceding identity. Thus fixed-tape prefixes with L>(1/2+ε)log² A at arbitrarily large starts would contradict Dirichlet GRH. This changes the prior sufficient contradiction threshold of 1, not the conjectured behavior of arbitrary Gilbreath tapes.

## Keep phase marks after merging equal discriminants

The exact discriminant differences Δ_r−Δ_0 are
    0, −125587260, −251172720, −376756380,
    −251176320, −376756380, −251172720, −125587260.
There are five distinct phase discriminants, but eight actual phase marks. If two marks r,s share a discriminant, then F_s(t)=F_r(t+(s−r)/8), by comparing leading and linear terms and using equality of the discriminants for the constant term. The pairs (1,7) and (3,5) have shifts 3/4 and 1/4. Their two forbidden roots from a single selected root are separated by roughly a quarter cycle in the shorter direction, giving a (3/4+O(1/p))p upper bound on the longest modularly clean window whenever their discriminant splits. At phase (2,6) the separation is a half cycle. Merging equal discriminants without retaining the phase labels discards this improvement.

More generally, when only two input heights u<v occur, and u,v,h are fixed, the half-turn criterion is exactly that the four-height segment between the chosen phases has half the full block's mass. If the full block has w high entries and that segment has k high entries, this is exactly 2k=w. The counting condition does not invoke primality. For mask 23 and interval [2,6), it is 2·2=4.

## Integer check

At A=1009 and p=13, the phase-2 root at t=0 is visible already: F_2(0)=1047553=13·80581. Its companion time for phase 6 is t=6 mod 13. For the full named-carrier check, the following replay tests all odd primes 7≤p≤251 and every start residue. It checks the exact half-turn shift and the maximum allowed unmarked gap whenever there are roots.

~~~python
from math import isqrt
h, B, S = 30, 2093160, (0,523272,1046544,1569816,1569834,2093106,2093124,2093142)
def f(A,r,t):
    return A+4*h*t*t+(B-4*h+r*h)*t+S[r]
for p in range(7,252):
    if any(p%d == 0 for d in range(2,isqrt(p)+1)):
        continue
    half = (p+1)//2
    for A in range(p):
        r2 = {t for t in range(p) if f(A,2,t)%p == 0}
        r6 = {t for t in range(p) if f(A,6,t)%p == 0}
        assert r6 == {(t-half)%p for t in r2}
        hit = sorted(r2|r6)
        if hit:
            assert max(b-a for a,b in zip(hit,hit[1:]+[hit[0]+p])) <= half
~~~

The [marked path and jets atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md) separates equality of comparisons from retention of named path locations. Here the comparison is an identical discriminant and the retained address is the fractional phase shift. This is an obstruction for actual prescribed endpoint primality; it is not a proof of the front of the prime-difference triangle.
