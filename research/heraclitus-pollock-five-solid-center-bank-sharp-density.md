# Five tetrahedral numbers: how many solid-symmetry centers are needed?

This does not prove Pollock's five-term assertion. It measures and partly repairs the obstruction in the particular five-slot symmetry model: two opposite pairs of indices and one free singleton. The [rank-two affine classification](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/cauchy_pollock_affine_cubic_cancellation_two_pairs_20261210.md) says this model exhausts full-rank rational affine cubic cancellation. The [older common-center construction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_moore_solid_axes_20261209/README.md) uses it to produce consecutive successful pairs; here the main new ingredient is controlling overlap of whole positive-shell target sets at different centers.

**Results.** A single equal odd-mean prime center p, with prescribed short ranges below, represents an explicit asymptotic constant times p³/√log p distinct integers. Any bank of o(√log P) comparable lifted centers of finitely many fixed shapes covers density zero in a cubic-scale interval. Conversely Θ(√log P) equal-shape prime centers in [P,1.01P] suffice to cover a fixed positive proportion of [P³/12,P³/8] with five positive summands. In this model the order of the size of a bank needed for positive coverage is therefore sharp. This does not establish full coverage.

## 1. The plane read from the solid

Write F(u)=(u³−u)/6, the tetrahedral number with original index u−1. With m=(p−1)/2, pair the indices m−j and m+1+j. Direct expansion gives
    F(m−j)+F(m+1+j)=F(m)+F(m+1)+p T_j,
where T_j=j(j+1)/2. Two such pairs and a singleton u give
    N=B_p+F(u)+pR,   B_p=(p³−p)/12,   R=T_j+T_k.
The residual equation reads a square slice of the tetrahedral sign frame: 8R+2 is a sum of two odd squares, or equivalently 4R+1 is a sum of two ordinary squares. In one direction rotate the odd coordinates by 45 degrees and rescale. Conversely if a²+b²=4R+1, the integers a,b have opposite parity and |a±b| are positive and odd, so j=(|a+b|−1)/2 and k=(|a−b|−1)/2 work. The parity mark is necessary for recovering the intended indices, not just the norm.

Fix α=1/16, β=1/64, γ=1/32. Let S_p consist of the targets produced by 2≤u≤αp and βp²≤R≤γp². Every norm witness here has T_j,T_k≤R<T_(m−1) for large p. Thus all five indices are positive, regardless of which two-square witness is used. For p in [P,1.01P] these targets all lie in [P³/12,P³/8] for large P.

## 2. A uniform two-norm sieve

Suppose two integer linear forms L_1(t)=a t+b and L_2(t)=c t+d have D=ad−bc nonzero. For primes ℓ≡3 mod 4, ℓ≥7, not dividing ac, two-square representability of both forms forbids exact valuation one in either. If ℓ∤D the roots mod ℓ differ, and this forbids 2(ℓ−1) residues mod ℓ². If ℓ|D use at least ℓ−1 forbidden residues. In the applications either a=c=4, or a=4q,c=4p where p,q exceed the sieve limit. Over an interval of H integers this gives the upper bound
    O( H/log H · G(D) ),   G(D)=∑_(d'|D) μ²(d')/d'.
Uniformity in D, the shifts, and the interval origin is important.

Details: apply [Selberg's upper-bound sieve, Theorem 13.1](https://kskedlaya.org/ant/chap-selberg.html#theorem-13-1) to the residue restrictions mod squares, with level Y=H^(1/10). For squarefree d' made of the sieving primes, the simultaneous bad count ρ(d') is multiplicative, ≤2^ω(d')d', and the remainder from counting an interval mod (d')² is O(ρ(d')). The standard upper-bound weights of that theorem are at most 3^ω(d') in absolute value and vanish above Y, so the total error is O(Y^5). The denominator uses h(ℓ)=g(ℓ)/(1−g(ℓ)), with g(ℓ)=ρ(ℓ)/ℓ². The Euler product over sieving primes up to Y^(1/16) is ≫ log H/G(D), by the prime number theorem in the fixed progression 3 mod 4; the missing second class at primes dividing D costs at most a bounded constant times ∏_(ℓ|D)(1+1/ℓ)=G(D). Indeed the factor change at each such prime is 1+1/ℓ+O(1/ℓ²). Under normalized Euler-product weights, the expected log of the squarefree product is ∑ g(ℓ)log ℓ ≤ (2+o(1))log Y/16. Markov leaves a fixed fraction below √Y, as needed in the denominator. This proves the stated uniform bound. For a single shift with 0<|D|≪p², the elementary split at ℓ=log(3+|D|) and Mertens give G(D)≪log log(3p).

## 3. One center has a leading constant

[Landau's two-square asymptotic](https://webdoc.sub.gwdg.de/ebook/serien/e/mpi_mathematik/2010/2010_022.pdf#page=1), with Landau–Ramanujan constant K, counts K x/√log x integers ≤x. The even norms are exactly twice the norms, by the Gaussian 45-degree rotation. Subtracting their count leaves (K/2)x/√log x odd norms, all 1 mod 4. Hence the number of permitted residuals R is
    (√2 K (γ−β)+o(1)) p²/√log p.
Multiplying by the number of allowed u counts occurrences, not distinct targets. A collision between u and v requires F(u)=F(v) mod p. The polynomial over F_p has at most three preimages for any value, and the short u range contains each residue at most once. This gives O(p) distinct pairs. Since F is strictly increasing there, any such collision imposes two shifted two-square norms on a residual with a nonzero shift of size O(p²). The preceding sieve bounds all duplicate pairs by O(p³ log log p/log p), a lower-order quantity. Therefore
    |S_p| = (√2 K α(γ−β)+o(1)) p³/√log p.
In particular this is a count of actual distinct positive-summand targets, not just local witnesses.

## 4. Different centers do not waste the whole bank on the same targets

For p≠q in [P,1.01P] fix two short singleton indices u,v. Their residue requirements combine to a single class of N mod pq. On its t-parameter, the two norms are
    L_p(t)=4(N−B_p−F(u))/p+1,   L_q(t)=4(N−B_q−F(v))/q+1,
with slopes 4q,4p and a t-interval of length O(P). The determinant is, up to sign and a factor 4, the constant
    D₀=pL_p−qL_q=p−q+4(B_q−B_p+F(v)−F(u)).
There are O(P) pairs with D₀=0 by strict monotonicity in v; they contribute O(P²) trivially. For all others apply the two-norm sieve.

The apparent log log loss is avoidable here by averaging. Multiply D₀ by 3 to clear denominators. For each prime ℓ≥5 and each u mod ℓ, this is a nonconstant cubic in v with unit leading coefficient, so it has at most three roots. For squarefree d' composed of such primes, CRT gives at most 3^ω(d')d' residue pairs. For d'≤P the short integer box therefore has O(P²·3^ω(d')/d') pairs with d'|3D₀. Multiplying by 1/d' and summing is O(P²), by convergence of ∏(1+3/ℓ²). For d'>P and D₀≠0, the sum over such divisors for each pair is at most τ(3D₀)/P=O(P^(-1/2)), using |D₀|≪P³ and the elementary divisor bound with exponent 1/6. Primes 2 and 3 only change the constant. Thus G(4D₀) averages O(1), and
    |S_p∩S_q| ≪ P³/log P.
For a bank of K_P=⌊√log P⌋ distinct primes in the band, the first moment of the multiplicity is ≫K_P P³/√log P, while its square-moment sum is O(K_P P³/√log P+K_P² P³/log P). Cauchy–Schwarz now gives a union of ≫P³ targets. The primes exist by the ordinary prime number theorem.

## 5. Why finitely many other fixed shapes do not remove the order barrier

For two centers with doubled means r p,s p for fixed positive integers r,s and scale p comparable to P, put X,Y equal to the doubled deviations. Then
    8(N−F(u)−2F(rp/2)−2F(sp/2))=p(rX²+sY²).
Either allowed parity coset of the doubled deviations is a subset of this binary quadratic form. For targets of size O(P³) the normalized norm is O(P²) and there are O(P) possible u. [Bernays's fixed-discriminant count, recalled in the same paper](https://webdoc.sub.gwdg.de/ebook/serien/e/mpi_mathematik/2010/2010_022.pdf#page=2) bounds the distinct positive norms by O_(r,s)(P²/√log P), after dividing out any common coefficient. Hence any one such center is bounded by O_(r,s)(P³/√log P), even dropping its parity and positivity filters on X,Y for the upper bound. For a bank of o(√log P) centers with shapes drawn from a fixed finite list, the union is o(P³). The result does not apply to an unrestricted nonlinear family or to centers of arbitrarily varying ratios.

The cube and FCC/BCC parity rules help select valid marked slices. This count shows why no fixed bounded collection of such lifted slices suffices for five-term universality. The remaining task is to cover every target, including those missed by even a positive-density prime-center bank.
