# A growing scale menu gives the logarithmic Haar tail for nonordinary Pell collisions

Fix m≥4. At the first nonordinary Pell rung put S=H²b, R_S=m²S+1, Y_S=mS R_S(R_S+1), and D_S=mY_S−1=R_S³−R_S−1. For each g|S, a unit in the doubled residue event A_(S,g) is congruent to −mg R_S² mod D_S. This follows from the [complete Pell inverse](https://github.com/eliottcassidy2000/math/blob/d64eb07d9dcb6d354709cd06caca73935f34e5ee/research/erdos_straus_complete_pell_rays_for_double_type_ii_rows_20261214.md).

Let `X→∞` and `H=floor(X^δ)` for any fixed 0<δ<2/9. For a Haar-random unit of the profinite integers,
```
Pr(there is an A_(S,g) with S≥X and g≤H)
 ~ δ C*_m log X / (2 m^6 X²),
C*_m = product over primes ℓ not dividing m of (1+ρ_ℓ/ℓ²),
ρ_ℓ = # roots of R³−R−1 mod ℓ.
```
In particular the probability of at least one nonordinary doubled residue in a row Y>K, with **no bound on the allowed scale or rung**, is Θ_m(K^(−2/3) log K). The growing-menu formula supplies a lower bound of the correct order; it does not assert the leading constant with the unrestricted menu. These are Haar probabilities for doubled residues, not an existence theorem for decompositions of arbitrary primes.

## Why different scales scarcely overlap

Set T=−p/m in the residue rings. On A_(S,g), T≡g R_S². Since x=R_S² satisfies x(x−1)²=1, T satisfies
```
P_g(T) = T³ − 2g T² + g² T − g³ = 0 mod D_S.
```
If two distinct scales g,h have compatible residues, G=gcd(D_S,D_V) divides the integer resultant Res(P_g,P_h). The monic cubic at g=1 is irreducible by the rational-root test; scaling preserves irreducibility, and the distinct P_g are not associates. Their resultant is therefore nonzero. Factoring over ℂ bounds its absolute value by O((g+h)^9), since the nine root differences are O(g+h). For equal scales the [fixed-scale compatibility lemma](https://github.com/eliottcassidy2000/math/blob/1526074ed786a08589f3ea5070f8ea406706493c/research/erdos_straus_fixed_scale_cubic_haar_tail_20261214.md) gives G≤|S−V| for distinct rows. These bounds use actual CRT compatibility, not independence.

The pair probability is zero if incompatible, and otherwise equals φ(G)/(φ(D_S)φ(D_V)). For every ε>0 we can use 1/φ(D_S)≪_(m,ε) S^(−3+ε). For unequal scales, sum the product bound over multiples S of g and V of h, then over g,h≤H; this is O_(m,ε)(H^9 X^(−4+ε) log²(2H)), with ε rescaled. For equal scales sum V>S; using G≤V and the spacing of multiples gives O_(m,ε)(X^(−3+ε)∑_(g≤H)g^(−2)). Both totals are o(X^(−2) log X) for δ<2/9. Bonferroni therefore identifies the main probability with its first moment.

## Uniform first moment and the Euler product

The [fixed-scale totient calculation](https://github.com/eliottcassidy2000/math/blob/1526074ed786a08589f3ea5070f8ea406706493c/research/erdos_straus_fixed_scale_cubic_haar_tail_20261214.md) works uniformly on dyadic intervals S∈[B,2B] for g≤√B. Indeed the number N of multiples is B/g+O(1)≥√B+O(1), and the discarded divisor tail above √N is O(N^(−1/4) exp(O(√log B))). Counting roots for d≤√N gives a normalized error O(N^(−1/2+ε)), plus the convergent Euler-product tail. The same estimates hold on initial subintervals with an error o(B/g) uniformly: take the cutoff √(B/g), keep the same root-error bound, and bound subinterval length by B/g. Partial summation and dyadic summation therefore give, uniformly for g≤√X,
```
sum over S≥X, g|S of 1/φ(D_S)
 = (C_(m,g)+o_m(1))/(2g m^6 X²),
C_(m,g) = product over ℓ∤mg of (1+a_ℓ),   a_ℓ=ρ_ℓ/[ℓ(ℓ−1)].
```
The harmonic sum of C_(m,g) up to H is asymptotic to C*_m log H. Expand C_(m,g)/C_(m,1) as a divisor sum with squarefree Euler coefficient at ℓ∤m equal to `−a_ℓ/(1+a_ℓ)` and zero at ℓ|m. The absolutely convergent harmonic average multiplies C_(m,1) by `1−a_ℓ/[ℓ(1+a_ℓ)]` at each prime. The product simplifies to `1+a_ℓ−a_ℓ/ℓ=1+ρ_ℓ/ℓ²`. This proves the announced first moment and union asymptotic.

For the unrestricted upper bound at this rung, pair divisors of S about √S, so on [B,2B] the total marginal mass is at most twice that from g≤√(2B). The uniform dyadic estimate remains valid there because B/g≫√B. It gives O_m(B^(−2)log B), summable dyadically. Farther rungs have only O_(m,ε)(K^(1/5+ε)) row–residue pairs through K by the [weighted rung census](https://github.com/eliottcassidy2000/math/blob/3fdcea3806091c9cace2e3d3923569712045b0ab/research/erdos_straus_pell_fifth_root_secondary_rung_20261214.md); dyadic summation against 1/φ(mY−1) bounds their marginal tail by O_(m,ε)(K^(−4/5+ε)). Finally convert X to (K/m⁵)^(1/3)(1+o(1)), which yields the unrestricted order claimed.
