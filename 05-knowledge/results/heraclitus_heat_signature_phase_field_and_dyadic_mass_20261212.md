# The field of a heat phase and the dyadic mass it remembers

Let A be the exact first-shell amplitude after dividing by the shell multiplicity in the [unshifted inverse](https://github.com/eliottcassidy2000/math/commit/af68c2974d9d6d606d8bf6a2755f08382087ff98), with the [elementary isolation and conductor search](https://github.com/eliottcassidy2000/math/commit/c1245540a4bab6c155d0f02a2d90f581750c1e94). Write
```
A = ∏_(k,u) [(4+ζ_k^u+ζ_k^(−u))/6]^(c_(k,u)),
```
where k≥3 is odd and u is a unit taken modulo sign. The c's encode the surviving weights after any growing lcm filter. Let D=lcm of the k's with nonzero weight. Empty signatures give A=1 and trivial group.

## Exact phase field and clock

Set H to be the subgroup of (Z/DZ)^× consisting of multipliers a such that c_(k,u)=c_(k,au) for every signed phase, with absent phases counted as zero. Then
```
Q(A) = Q(ζ_D)^H.
```
In fact the cyclotomic Galois action multiplies every phase by a. Clearly a preserving the weights fixes A; the first-shell inverse's multiplicative uniqueness proves the converse, including overlapping conductors. For the absolute primitive field conductor one may equivalently take the least divisor M of D for which the reduction kernel to (Z/MZ)^× is contained in H. This is the usual conductor of a cyclotomic subfield, and the least realization among divisors follows directly by Galois correspondence.

For a good prime p coprime to the used odd block sizes, on the normalized marked heat clock the amplitude at depth r is a cyclotomic conjugate by p^(−r) of the amplitude at base phase. The period of the whole mark is the order of p in (Z/DZ)^×/H. This extends the [single-block period](https://github.com/eliottcassidy2000/math/commit/4d82a72545107904fcf92bf1586b877a99408162) beyond independent clocks: the signed phases can be synchronized or symmetrized by several marks. It does not establish simultaneous critical-time occurrence across several primes (a separate real-logarithm question).

## Fixed-only signatures give a prime-support overlap graph

If no block family grows, each marked conductor k has just one occupied phase (repetitions of that size add weight). Then H consists of those a with a≡±1 mod k for every used k. Make a graph with vertices the primes dividing D, joining two when they occur in a common used conductor. For each prime, the largest prime-power occurrence forces one sign at that full prime power. An overlap in any conductor forces the signs of its prime vertices to agree; signs agree on all powers automatically because the primes are odd. Conversely assigning one sign per connected component gives an element of H by CRT. If there are c components and D₁,…,D_c are their corresponding full prime-power products, then
```
|H|=2^c,  [Q(A):Q]=φ(D)/2^c,
Q(A)=compositum of the real cyclotomic fields Q(ζ_(D_i))^+.
```
Thus recording only the lcm misses a real field difference. Example: fixed sizes 3 and 5 separately have D=15 and Q(A)=Q(sqrt(5)). One fixed size-15 block gives the same D but the whole degree-four real field Q(ζ₁₅)^+. The base-two period is 2 for the separate blocks and 4 for the joint block: 2²=4 is +1 mod 3 and −1 mod 5, but not ±1 mod 15. Both statements remain true with any positive multiplicities in these examples. With growing families some conductors may have many occupied phases; the subgroup formula above still works, but the simple overlap graph need not.

## The amplitude already reports its total weight at 2

Let C=Σc_(k,u) be the surviving fixed mass, ignoring reduced conductor one. At any place over 2, with v₂(2)=1, the numerator 4+ζ_k^u+ζ_k^(−u) is a unit: modulo 2 it could vanish only if the reduced ζ has square one; its exact odd order k>1 survives reduction. Hence
```
v₂(A) = −C.
```
There is no need to know D or find any primitive primes to read C from the exact algebraic amplitude. In particular the input size bound used in the finite separation estimate can be recovered exactly **after** reading the amplitude, though this is not an algorithm for extracting a valuation from an arbitrary floating-point measurement.

At 3, write C_(3^a)=Σ_u c_(3^a,u). The corresponding exact formula, with v₃(3)=1, is
```
v₃(A) = −C + Σ_(a≥1) C_(3^a)/3^(a−1).
```
For k not a power of 3, the numerator is a unit: its reduction multiplied by ζ is (ζ−1)² in characteristic three, and the prime-to-three part of its order survives. At k=3 the numerator is 3. For k=3^a with a≥2, rewrite the numerator as 6+(ζ−1)²/ζ. The cyclotomic uniformizer has v₃(ζ−1)=1/φ(3^a), so the second term has strictly smaller valuation than the first. This gives the stated weighted count. Thus the exact heat amplitude records unweighted and ternary-weighted counts by different local readouts, without making them independent geometric clocks.
