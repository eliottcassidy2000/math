# Folded radix rectangles: no curve can carry the twin weight

The [upper-product divisor switch](https://github.com/eliottcassidy2000/math/blob/2ce0cfba29bd8250c4d47ce1f0771d36f4d177ea/research/hardy-littlewood-two-mark-upper-product-tail-divisor-switch.md) controls the high/high corner, and the [independent-switch and strip lemma](https://github.com/eliottcassidy2000/math/blob/81234f4c4a6d559a91a60658cb40c5bd7184ea36/research/hardy-littlewood-twin-radix-independent-divisor-switch.md) keeps track of all four orientations. A joint rather than marginal estimate follows: **away from the joint square-root seam the cost is proportional to the area of the rectangle**, not merely either side length. In particular every subsequential limit of these bounded normalized twin measures is absolutely continuous. No twin-prime asymptotic is used.

## A joint rectangle estimate with mixed switches

Fix t distinct tested offsets h_i and m distinct marked offsets d_j, disjoint from the tested set. Let n∈[X/2,X], with n+h_i prime for every i. For each ordered selection p_j|n+d_j of first prime divisors, attach mass
```
((log X)^t/X) ∏_j (log p_j/log X)
```
at u_j=log p_j/log X. Consider intervals I_j for the u_j. If
```
Σ_j sup_{u∈I_j} min(u,1−u) ≤ θ < 1,
```
then their joint mass is
```
≪_(offsets,θ) ∏_j (|I_j|+1/log X).
```
The trivial extension of I_j up to log(X+max|d_j|)/log X does not change the estimate. This is an upper bound, even if there are no actual prime tuples.

Indeed, at each mark keep the smaller of p_j and (n+d_j)/p_j, calling the retained modulus a_j. Split by which side is kept (assign ties consistently). For an unswitched mark, a_j is prime and lies in the original range; for a switched mark it lies in the inverse exponent range with endpoints multiplied by bounded factors because n is dyadic. For any fixed retained tuple, the original primes are determined by n: the switched ones must satisfy primality as additional linear forms. In a nonempty CRT packet, gcd(a_j,a_k)|d_j−d_k, so with q=lcm(a_j) we have q≥C⁻¹∏a_j: the ratio ∏a_j/q divides a product of fixed pairwise gcds. The folded bound gives q≪X^θ. All points in the packet occupy one progression of length O(X/q).

With s switched marks, sieve the t+s linear forms in that progression. At primes outside q and the fixed nonzero product of pairwise offset differences, roots are those of the distinct offsets under one affine coordinate map, even after quotienting the switched forms. All switched quotient primes are at least a constant times √X; all original tested primes are of size X. We may ignore primes dividing q and the fixed difference product, and choose the sieve depth a sufficiently small fixed power of X/q. The [Selberg upper sieve for linear forms](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.538.pdf) gives
```
≪_(offsets,θ) X/(q (log X)^(t+s)) ∏_j G(a_j),
   G(a)=∏_{p|a, p>2(t+m)} (1−(t+m)/p)^−1.
```
Here the excluded fixed small primes cost only a fixed factor; the variable bad primes contribute the displayed factors. Equivalently this uses the usual upper sieve with each included prime having exactly t+s forbidden residues. A sieve depth small enough in X/q absorbs the counting remainder uniformly; omitting primes is a legitimate upper bound, even for packets with a local obstruction.

For an unswitched mark use the weight log a_j and its prime harmonic sum Σ G(p)log(p)/p≪1+log(B/A) on [A,B] by Chebyshev and dyadic decomposition. For a switched mark use weight O(log X), and Σ G(a)/a≪1+log(B/A) on the inverse interval. The latter follows by expanding G=1*g, with g squarefree and g(p)≪1/p, so Σ g(d)/d converges. The s factors of log X exactly pay for the s extra forms. Each harmonic sum contributes O(1+|I_j| log X); normalizing gives the claim. Allowing duplicate selected primes does not remove the pairwise-gcd constraint; it was forced by the original shifted values, not imposed as a new restriction.

## Consequence for the two-mark twin plane

Take tested offsets 0,2 and marks 1,3. The only point where min(u,1−u)+min(v,1−v)=1 is (1/2,1/2). In any compact region avoiding this point, small rectangles have a common θ<1; every limit measure is bounded locally by a constant times area there, by covering open sets with such rectangles and passing to the limit. At the missing point the [one-mark strip lemma](https://github.com/eliottcassidy2000/math/blob/81234f4c4a6d559a91a60658cb40c5bd7184ea36/research/hardy-littlewood-twin-radix-independent-divisor-switch.md) makes the mass of a shrinking neighborhood O(η), uniformly in the limit. Thus there is no atom there either. Boxes use the joint estimate, not an independence assumption. The same results apply to the global normalized measure n≤X: truncate n<X/D at O(1/D) normalized mass by the usual tuple upper sieve and trivial total factor weight, and sum finitely many dyadic panels before sending D→∞. Log-coordinate scale changes by O_D(1/log X).

So even a curve of shifted divisor identities, or any other fixed Lebesgue-null set of exponent pairs, cannot support an asymptotic positive mass. There can still be an unknown nonconstant density, or no nonzero limit at all. No prime-weighted main term or value for the Hardy–Littlewood deficit follows.
