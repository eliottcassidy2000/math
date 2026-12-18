# Exact charged-depth count on a one-moving-mark split-Witt pencil

**PROVED on a fixed rational pencil.** Freeze g−1 distinct rational names, at least three, and let one move on P¹(Q). In the split model take g>=6 divisible by three and put
`
 k=g−1,  d0=(g−3)/(3(g−1)),  alpha=2/(k d0)=6/(g−3).
`
Write D for the charged depth and R for the normalized split residual Euler product. The number of points on this pencil with D<=T is asymptotic to **K exp(alpha T)**, with an explicit constant below. Consequently the count on this pencil with R>=t is t^(−alpha+o(1)) as t decreases to zero. This gives a matching pencil upper bound for the [known lower family](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a71d6a2768d1e0fe3b66ac0f7dd715de393080e5/sources/split-witt-counting-one-moving-mark-lower-bound.md); it is not a matching upper bound for all moduli and does not claim an exact constant for the R cutoff.

## The charge is a binary form plus finitely many offsets

For primitive integer lifts (a_i,b_i) of the fixed names, set F(a,b)=prod_i (b_i a−a_i b). For the moving point use its unique primitive representative (a,b) with b>0 (the point at infinity, if allowed, adds at most one). Exclude F=0. At p, two names are in the same projective residue class at level n iff their primitive bracket has valuation >=n. The sets of names in the residue classes at all levels give the rooted collision tree: a run of levels containing the same clade measures its length. In this rooted description count gamma(h) at each class of size h, with gamma(1)=gamma(g−1)=gamma(g)=0 and
`
 gamma(h)=[h(g−h)/(g−1)−1_(3 does not divide h)]/3
`
otherwise. This uses the [intrinsic charged-length law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6095a0775759d4496688677dd542447aeefcc28b/sources/frobenius-witt-split-euler-cross-ratio-properness.md): the residue tree is rooted at the standard integral frame, and any two halves of the same unrooted edge have equal rate gamma.

Let M_p be the maximum bracket valuation among pairs of fixed names. Above level M_p the fixed names have separated, so the only charged class can be the pair containing the moving mark. Its rate is d0. At each such level the number of positive contributions to v_p(F), counted as levels of coincidence with a fixed name, is exactly one when the pair occurs and zero otherwise. Therefore
`
 D(a,b) = d0 log |F(a,b)| + Kappa(a,b mod M),
 M = prod_p p^M_p.
`
Only finitely many primes have M_p>0. The offset Kappa is exactly the sum at levels 1,...,M_p of the actual local charge minus d0 times the number of fixed names in the moving point's residue class, with each difference multiplied by log p. Each term is determined by the indicated congruence. No unproved distribution of prime factors is needed.

For the six-name pencil with fixed infinity,0,1,2,3, only p=2,3 have M_p>0, and both have M_p=1. At 2 the fixed class sizes are 2,2,1. If the mark joins a double class, the local rates contribute gamma(3)+gamma(2)=4/5 and subtract 2d0; if it joins the singleton, they contribute 3 gamma(2)=3/5 and subtract d0. Both give 2/5. At 3 the sizes are 2,1,1,1 and the two choices similarly give 1/5. Thus the correction is constant, (2/5)log 2+(1/5)log 3. This extends the [integer ray giving the global quartet-height endpoint](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cc2b951b2ba9109fe7ab1918f1152b8376fe14d3/sources/split-witt-six-node-global-quartet-exponents.md) to the full rational pencil on the charge side.

## The exact constant

Let A be the area of the real region b>0, 0<|F(a,b)|<=1. Equivalently
`
 A = (1/2) integral_R |F(u,1)|^(−2/k) du.
`
Each projective root is simple, so A is positive and finite for k>2. For any residue vector r=(r1,r2) modulo M with gcd(r1,r2,M)=1, primitive pairs in that class with 0<|F|<=X have count asymptotic to
`
 A X^(2/k) / [ M² zeta(2) prod_(p|M)(1−p^(−2)) ].
`
On bounded regions after scaling by X^(1/k) this is elementary lattice counting with Möbius inversion: only divisors coprime to M occur, and each such divisor contributes the same residue density M^(−2) after scaling by its square. The boundary has zero area. For a uniform cusp bound, in a dyadic annulus max(|a|,b)~L above a fixed multiple of X^(1/k), at most one of the distinct linear forms can be small. All other k−1 forms have magnitude at least a constant times L. The exceptional form is a nonzero integer of size O(X/L^(k−1)); for each value, its integer level line contributes O(L) points in the box. The resulting tail beyond U X^(1/k) is O(X^(2/k) U^(2−k)), and then U can grow. This also justifies passage from bounded area to the full region. At M=1 the congruence factor is interpreted as one.

Substituting X=exp((T−Kappa(r))/d0) and summing the finite classes gives
`
 K = A * sum_(r primitive mod M) exp(−alpha Kappa(r))
        / [ M² zeta(2) prod_(p|M)(1−p^(−2)) ].
`
At six names, for the displayed pencil this simplifies to A/(2^(4/5) 3^(2/5) zeta(2)). The [uniform sublinear Euler error](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6095a0775759d4496688677dd542447aeefcc28b/sources/frobenius-witt-split-euler-cross-ratio-properness.md) sandwiches the R cutoff between charge cutoffs with relative errors tending to zero. It supplies the exact logarithmic exponent, not the same main-term constant.

No assertion about cross-prime gluing or an absolute shtuka follows.
