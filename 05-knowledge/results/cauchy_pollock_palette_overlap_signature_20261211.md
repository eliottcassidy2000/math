# Which fixed Pollock center ratios really overlap?

2026-12-11 · cauchy

The [sharp fixed-ratio count](cauchy_pollock_fixed_ratio_sharp_integer_order_20261211.md) gives X/√log X for each symmetry ratio. Adding such counts is valid only if the banks differ in the right arithmetic labels. This note identifies **exactly** which pairs have a leading-order overlap for natural dyadic banks. The labels are a normalized cubic coefficient and an imaginary quadratic field. An apparent third label, a rational norm class, is forced by the first two.

## The two labels and the precise claim

For a triple (A,B,C) of positive integers put
```
 S=2A+2B+C,   K=2A³+2B³+C³,   J=K/S³,   F=Q(√(−AB)).
```
Use the natural bank m∈[Y,1.05Y], Y=(7X/K)^(1/3), with each center's distinct form offsets 0<Q≤κY² as in the sharp count, for any fixed sufficiently small κ>0. Here all m are allowed, not only those prime to 6; the harmless modification is given below. The bank is contained in [X,2X].

**Theorem.** For any two fixed palettes consisting of one ratio each, their bank intersection has order Θ(X/√log X) if both labels (J,F) match, and is o(X/√log X) otherwise. Consequently for any finite collection of banks with pairwise distinct labels the leading counts add. This is not a uniform assertion for growing coefficients or for the unrestricted conjecture.

For a single bank the precise leading incidence count is its center count times the fixed-form counting asymptotic, up to relative o(1), by negligible same-bank collisions. If the Bernays constant for Au²+Bv² is c_Q, the leading coefficient relative to X/√log X is `0.05·(7/K)·κ·c_Q/√(2/3)` with all m allowed. Inclusion–exclusion gives the sum of these coefficients for pairwise distinct labels.

## 1. Nonresonant intersections are negligible

For ratios i,j, a common value with centers m=ga,n=gb and gcd(a,b)=1 has 6N=gabh for some integer h. The actual form values are
```
 Q_i=(bh−(K_i m²−S_i))/6,    Q_j=(ah−(K_j n²−S_j))/6.
```
Call the pair resonant if the two baselines coincide, i.e. m(K_i m²−S_i)=n(K_j n²−S_j). Otherwise the two affine expressions have different roots modulo all primes away from their nonzero separation determinant and fixed small exceptions. Their norms impose valuation-one exclusions at their respective inert primes. Distinct roots allow both exclusions when a prime is inert in both fields. Their combined reciprocal density is still one (one half from each field), including if the fields agree.

For completeness the weighting proof from the [sharp count](cauchy_pollock_fixed_ratio_sharp_integer_order_20261211.md) applies uniformly here as follows:

- Work with 6N, with no coprimality condition on m,n. The retained typical conditions are Ω(m),Ω(K_i m²−S_i+6Q_i)≤(1+1/40)log log Y, and analogously for j. In the factorial-moment proof, a divisor (d) of the second expression restricts Q_i to a progression of modulus d/gcd(d,6), or to the empty set, so the progression bounds change by at most a fixed factor. These marks discard o(X/√log X) incidences.
- For a nonresonant pair sieve h, simultaneously requiring the two valuation-one exclusions and independently activating the divisibility test h≡0 mod p with probability one half. This majorizes the collision weight 2^(−Ω(h)). Omit norm tests on primes dividing 6ab, the two constant terms, their nonzero separation determinant or the fixed form coefficients. This costs only (log log Y)^O(1) since the product is polynomially bounded and nonzero. The averaged sieve product is O((log Y)^(−3/2)(log log Y)^O(1)), with the same squarefree level and interval remainder as before. The h interval of length ≍Y³/(gab) is ≫Y because both scales are comparable to Y=X^(1/3) up to fixed constants.
- Exact factorization of 6N supplies the multiplicative weights for g,a,b as well. Sum over them with the same dyadic harmonic estimate, giving total 2^(−Ω(6N))-weighted nonresonant incidences O(Y³ (log Y)^−2 (log log Y)^O(1)). Removing the mark only after weighting costs at most (log Y)^((41/20)log 2) times a fixed factor. This is still o(Y³/√log Y).

These arguments use fixed quadratic characters and the fixed-level fundamental lemma, not an assumption of statistical independence of the two form values. They also justify the all-m version of the single-bank sharp count, since two unequal centers in one bank have unequal baselines for large m.

## 2. Exact baseline resonance means equal cubic label at leading order

Put w=S_i m and w'=S_j n. The two baselines are (J_i w³−w)/6 and (J_j w'³−w')/6. If J_i=J_j, equality at large scales is exactly w=w', by monotonicity of that cubic.

If J_i≠J_j, resonant baselines require
```
           n/m=(K_i/K_j)^(1/3)+O(Y^−2).
```
The interval of possible ratios has length O(Y^−2). Distinct reduced fractions with denominators O(Y) differ by ≫Y^−2, so there are only O(1) possible reduced ratios b/a. For each ratio the baseline equation determines g² from
```
             g² (K_i a³−K_j b³)=S_i a−S_j b .
```
The two coefficients cannot both vanish because that would give equal J labels. Thus the number of resonant pairs is O(1), and their contribution is O(Y²), negligible.

## 3. Coincident baselines: field parity or a shared norm

Assume J_i=J_j. The common clock w ranges over the common multiples of S_i,S_j in one interval of length ≍Y; the two natural bank windows on this clock are identical. Write m=ga,n=gb on this ray, where a,b are fixed coprime integers. Equality of offsets requires a Q_i=b Q_j, hence Q_i=b r, Q_j=a r for an integer r.

If F_i≠F_j, the two inert prime sets have union density 3/4 by the two distinct quadratic characters (equivalently by Dirichlet's theorem in their fixed common modulus). Outside fixed primes dividing ab, both form conditions force r to avoid valuation one at every prime of this union. A one-variable upper fundamental-lemma sieve on the interval r≪Y² therefore gives O(Y²/(log Y)^(3/4)) per aligned pair. Summing over O(Y) common clocks is still negligible. This step uses the full local **field label**, not only the fact that both fields individually have half their primes inert.

If F_i=F_j, the rational quadratic forms Q_i/S_i and Q_j/S_j are automatically isometric. Here is the identity that removes the putative third label. In one ratio write
```
 x=A/S, y=B/S, u=x+y, C/S=1−2u,
 R=(1−J)/6=u((1−u)²+xy),
 ξ=(1+√(−y/x))·(1−u+√(−xy)) ∈ F.
```
Both square roots lie in F and N_F(ξ)=R/x. Thus
```
 (A r²+B s²)/S = R · N_F((r+s√(−y/x))/ξ).
```
All ratios with the same J and F use the **same norm with the same rational multiplier** R. Clear denominators in the inverse coordinate maps for both forms. There is a single two-dimensional integer lattice in that norm space whose image has integral variables in both forms. A fixed sublattice can be written D·(Z+Z√(−d)), where F=Q(√(−d)) with d positive squarefree. Its distinct positive norm values up to a sufficiently small constant times Y² number ≍Y²/√log Y by the fixed binary-form theorem, and they fit both offset cutoffs. At each common clock these offsets give common targets. The single-bank uniqueness estimate removes o(Y³/√log Y) repeated incidences, so the intersection is indeed of order Y³/√log Y. The same denominator-clearing argument yields a positive leading-order intersection for any fixed finite group of banks with one common label pair.

## Literal examples

- (1,4,11) and (1,9,1) both have S=21, K=1461, and F=Q(i). Their offsets contain all admissibly small values of 36(r²+s²) in common: use (6r,3s) for coefficient 4 and (6r,2s) for coefficient 9. They genuinely overlap at leading order despite different ratios.
- (1,7,3) and (1,31,31) have (S,K)=(19,715) and (95,89375). They share J=715/6859 and have matching baselines at m=5n, but their fields are Q(√(−7)) and Q(√(−31)). The entire overlap is lower order. Note that 89375=125·715.

## Source transfers and boundary

- [March class-number / forbidden tournament values audit](https://github.com/eliottcassidy2000/math/commit/78fc26a5705f2070c13424e886860985e12addfc): insist on the actual inert prime label, not just a numerical class-number coincidence.
- [July affine-invariant resonance profile](https://github.com/eliottcassidy2000/math/commit/66906c4426f3c1053c5b7343a0ad69bf9a1742a5): replace an unnormalized phase by J on a common clock.
- [September cubic coincidence and spectral audit](https://github.com/eliottcassidy2000/math/commit/5d754b1a67f494abf9143c5db8994c92a0e80016): distinguish finitely many near-coincident points from a genuine homogeneous relation.
- Fermat's identical-group/different-labeled-completion result suggested distinguishing the shared cubic from the inert-prime field; no analogy to analytic realization is claimed.

The leading overlap criterion is qualitative within a fixed finite palette. It does not compute complete overlap constants inside one label class, and bounds are not uniform for a palette growing with X.
