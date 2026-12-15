# A natural route from −1/12 to 60, and a marked Moore seam

**Two exact comparisons, not an identification of the carriers.** The [seven-sheet scale theorem](https://github.com/eliottcassidy2000/math/blob/2c5691d43c8186d5060c968bc562b454d5b02f71/research/deck-orientation-seven-sheet-sharp-stock-multiplier-sixty.md) gives 60 as a joint lattice exponent. The old [golden-norm p,p³,p²qr cards](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) use prime splitting in a different carrier. The connections below specify what survives and where the numbers diverge.

## Modular group: the relation is an identity, not a factor coincidence

The orbifold Euler characteristic of SL₂(Z) is 1/4+1/6−1/2=−1/12 by the C₄ *_{C₂} C₆ decomposition and its Bass–Serre tree; see [Lück, Patchkoria and Schwede](https://www.math.uni-bonn.de/people/schwede/character_orbispace.pdf#page=38). It equals the zeta value ζ(−1)=−B₂/2 ([DLMF](https://dlmf.nist.gov/25.6.E3)). For an odd prime p, reduction SL₂(Z)→SL₂(F_p) is onto because elementary matrices lift. The principal congruence subgroup Γ(p) acts freely on the tree: reduction preserves the orders of the finite vertex stabilizers C₄ and C₆, even for p=3 (the projective order-three generator is then nontrivial unipotent). So this subgroup is free and
```
rank Γ(p)−1 = −χ(Γ(p)) = p(p²−1)/12.
```
In the finite quotient the split and nonsplit tori have orders p−1 and p+1, and a negative unipotent has order 2p. Every element is of one of these types, or central, by its degree-two characteristic polynomial. Both tori are cyclic: the split torus is F_p^×, the nonsplit torus the norm-one elements of F_(p²)^×. Consequently
```
exp SL₂(F_p) = lcm(p−1,p+1,2p) = p(p²−1)/2
             = −6 χ(Γ(p)).
```
This gives 12 at p=3 (rank 3), and 60 at p=5 (rank 11), with −1/12 doing real work as the Euler mass of the same infinite modular group. The deck proof yields 60 by independent forced orders 3,4,5 plus repair; the modular proof yields 60 from orders 4,6,10. Both retain the strongest local order at each prime. There is no map shown between their states.

For an odd prime power, exp SL₂(Z/p^a)=p^(a−1) exp SL₂(F_p). The reduction kernel has exponent dividing p^(a−1) by the binomial expansion; the upper unipotent with entry 1 has order p^a, and lifts of the two tori force the prime-to-p factor. Thus the p³ reduction grows by p² in exponent, while the index and the magnitude of the Euler characteristic grow by p⁶. For distinct odd p,q,r, the p²qr carrier takes the **LCM**, not the product, of p·exp SL₂(F_p), exp SL₂(F_q), exp SL₂(F_r), by CRT. In the exact mixed case 60=2²·3·5, the mod-4 group has exponent 12: its mod-2 quotient has exponent six, the kernel has exponent two, and integral examples of orders three and four attain both factors. Hence exp SL₂(Z/60)=lcm(12,12,60)=60. By contrast 60 is *not* a magnitude of the old golden row norm: the inert prime 3 has odd valuation, even though the factorization literally has the p²qr form. The Bernoulli next value also distinguishes the rules: ζ(−3)=1/120 rather than 1/60.

## Which Berggren clock really makes an odd Moore cycle?

Use the usual primitive Pythagorean parameter frame (m,n), m>n>0 with opposite parity and gcd 1. The three Berggren moves can be written (2m−n,m), (2m+n,m), (m+2n,n) with the branch order chosen at will. In the last branch the slope t=m/n is translated by 2. The actual rational branch never closes; mod an odd prime p the **marked slope** clock is a p-cycle on the affine line. As an undirected graph it is the degree-two Moore graph at diameter (p−1)/2. This is a quotient of *one branch* of the ternary tree, not the full tree and not an assertion that the edges are unit distances.

Keep the ordinary map from Pythagorean parameters to unit directions
```
u(t)=((t²−1)/(t²+1), 2t/(t²+1)).
```
For p≡3 mod 4 the entire affine clock has distinct defined directions (recover t from the ratio of the second coordinate to 1 minus the first). For p≡1 mod 4 the two poles break this chart; in particular 3 and the other four known Fermat primes do not behave uniformly on it. At defined sites the squared chord from t to t+2 is
```
16 / [(1+t²)(1+(t+2)²)].
```
The equation for a unit chord has degree four. Thus for p≥7 with p≡3 mod 4 at most four of the p marked Moore steps are unit edges in this chart. Over the rationals the stronger [existing parity argument](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/lagrange_collatz27_moore_eisenstein_unit_distance_hexagon_20261212.md) forbids any odd unit-distance cycle: a rational unit step has odd reduced denominator and the mod-2 coordinate sum flips. The real plane admits the regular odd polygon of unit side, but this observation neither produces nor excludes a high-chromatic real unit-distance graph for Hadwiger–Nelson. The useful transfer is the exact difference between a closed modular address, a retained unit-direction chart, and an actual unit edge.

## Fermat stop condition

For F_n=2^(2^n)+1 a prime divisor ℓ has ord_ℓ(2)=2^(n+1). For n≥2 this already makes ℓ≡1 mod 8; the quadratic character of 2 is then +1, so the order actually divides (ℓ−1)/2 and ℓ≡1 mod 2^(n+2). This is the legitimate moving cutoff in a factor search (see [Conrad's Fermat factor note](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf)). It is not a finite cutoff for the conjecture: the F_n are pairwise coprime, so any fixed finite bank of prime divisors can see only finitely many different indices. The five primes 3,5,17,257,65537 are the only known ones; neither the split-torus clock nor the degree-two cycle rules out a later prime.
