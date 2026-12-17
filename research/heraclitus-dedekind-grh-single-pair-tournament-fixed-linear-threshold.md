# All Dedekind GRH on one moving pair, with an exact linear triangle test

**Theorem.** There is an explicit ordinary tournament T_X on exactly 2 floor(2√X)+7 vertices for each integer X≥3, with no marked vertices needed at readout. For its cyclic-triangle deficit Δ_X from the regular maximum, the following are equivalent:
- all Dedekind zeta functions of number fields satisfy GRH;
- Δ_X≤X for every X≥3;
- Δ_X≤X for all sufficiently large integers X.

Only **one pair of opposing scores** is changed at each X. The field assigned to X varies, but a fixed field is sampled at bounded gaps forever. This extends [the all-conductor score compiler](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md) in three specific ways: includes non-Galois number fields, uses an exact linear threshold rather than a subpower tolerance, and has unconditional order O(√X). It is different from the archived [finite-family thinning bank](../05-knowledge/results/one_ordinary_prime_bank_dedekind_grh_splitting_20261212.md), which reads a one-sided prime-budget envelope.

## Arithmetic selector, with a finite computation at each scale

Enumerate K_i (i≥1) by listing monic integer irreducible polynomials degree and height bounded by increasing stages, breaking ties by a fixed lexicographic rule, and using their quotient fields. Skip repeated polynomials; duplicate presentations of a field are harmless. The primitive element theorem and scaling to an algebraic integer make this exhaustive. Put i=1+v₂(X). The times assigned to fixed i are exactly X≡2^(i−1) mod 2^i, an arithmetic progression of gap 2^i.

Write n_K for the degree, D_K for the positive absolute discriminant, and set A_K=100(1+n_K+ceil(log₂ D_K)). Define
```
R_K(x) = Σ_(N𝔭^a ≤ x) log(N𝔭)(1 − N𝔭^a/x) = ψ_K^(1)(x)/x,
E_K(x) = R_K(x) − x/2.
```
Use certified rational intervals to get a bracket [l,u] of width ≤1 for E_(K_i)(X)/A_(K_i). If l≥0 choose d0=floor(l); if u≤0 choose d0=ceil(u); otherwise choose 0. Then |d0|≤|E/A| and |d0−E/A|≤2, also when the interval contains zero. This uses finite prime-ideal factorization and log approximation, not a transcendental exact-floor oracle or zeros of a zeta function. Saturate d0 at ±H_X, H_X=floor(2√X), to obtain d. The clamp keeps unconditional board size fixed.

## Exact ordinary triangle read

Put m=H_X+3; start with the regular cyclic tournament on N=2m+1 vertices, oriented by the first m positive residues modulo N. Use the ordered pair 0,m. There are m two-edge paths m→w→0 and m−1 two-edge paths 0→w→m, so reversing the two arcs on |d| paths of the appropriate sign changes the two endpoint scores to m+d,m−d and leaves every intermediary's score at m. Distinct intermediaries give distinct arcs. A tournament has binom(N,3) minus Σ_v binom(deg⁺v,2) cyclic triples. It follows **exactly** that
```
Δ_X = N(N²−1)/24 − C₃(T_X) = d².
```
The proof only needs the ordinary directed 3-cycle count and board order, not the marks used to construct it.

## Uniformity, and why sparse sampling doesn't hide a zero

If ζ_K satisfies GRH, the [smoothed prime ideal estimate of Grenié–Molteni, Theorem 1.1](https://arxiv.org/pdf/1312.4465#page=3) gives |E_K(x)|≤A_K√x for x≥3. To see the stated coarse constant uniformly, divide their first-integral bound by x, discard negative degree terms in the coefficients, and use log x≤√x and log D_K≤ceil(log₂ D_K); the separate estimate for Q is smaller too. Hence |d|≤√X and Δ_X≤X at every scale.

Conversely, if Δ_X≤X eventually, the clamp was inactive at such X: H_X>√X for X≥3. Thus |E_K(X)|≤A_K(√X+2) eventually on the arithmetic progression for every fixed K. On each compact interval R_K is continuous and piecewise differentiable. Its derivative off the breaks is at most ψ_K(x)/x≤n_K log x: at rational norm p^j, the total coefficient is ≤n_K log p, since the residue degrees of the contributing prime ideals sum to ≤n_K. This extends the fixed-K estimate to all real x with only O_K(log x) loss, using the bounded gaps.

For Re s>1, termwise integration gives
```
∫_1^∞ E_K(x) x^(−s−1) dx
  = (−ζ'_K/ζ_K)(s)/(s(s+1)) − 1/(2(s−1)).
```
The estimate makes the left holomorphic for Re s>1/2, whereas a nontrivial zero with real part greater than 1/2 would give a genuine pole on the right: the kernel has no zeros there, and the subtracted pole at 1 cannot cancel it. The functional equation gives GRH for each K. The proof also shows that if a field violates GRH, the triangle test fails infinitely often in **that field's own progression**.

Dirichlet GRH follows as a subcase by cyclotomic factorization, without any assertion about Artin holomorphy or general automorphic L-functions. A finite list of passing boards does not prove GRH. Clipping preserves this fixed-threshold test but intentionally loses the off-line growth exponent. Dropping clipping recovers the single-pair version with board size depending on |d0|. The separate [primitive conductor port test](https://github.com/eliottcassidy2000/math/blob/60f6dbdf06addc2600905e2f5fdb4c3d2341d54e/research/dirichlet-grh-primitive-port-cycles-and-erasure-threshold.md) retains character support information that no single score pair claims to recover.

## The logarithmic average test also works, but remove clipping first

Let Δ̃_X=d0(X)² be the unmarked triangle deficit of the same single-pair compiler with m=|d0(X)|+3. Then all Dedekind GRH is also equivalent to
```
Σ_(3≤X≤Y) Δ̃_X/X = O(Y).
```
The direct implication is termwise. Conversely the summands are nonnegative, so for each fixed K the sum restricted to its own arithmetic progression obeys the same bound. For real x use the previous sample X on that progression. The derivative bound and rounding give |E_K(x)|≤A_K |d0(X)|+O_K(log(2x)); each interval has length 2^i, with weight dx/x at most 2^i/X. Squaring and summing intervals gives ∫_1^Y |E_K(x)|² dx/x=O_K(Y) (the rounding/interpolation contribution is O_K(log³(2Y))). On dyadic shells [2^j,2^(j+1)], Cauchy–Schwarz now bounds the absolute Mellin integral by O_K(2^{j(1/2−Re s)}). The sum is locally uniformly convergent in Re s>1/2 and excludes the same zeta poles. In contrast, applying the average test to the *clipped* board gives O(Y) unconditionally, since every term Δ_X/X≤4. Sparsity in x and saturation of the observable have different consequences.

As a finite combinatorial replay, direct triple enumeration for all signed displacements |d|≤m−3 and 6≤m≤15 verified the exact d² deficit in 160 boards.
