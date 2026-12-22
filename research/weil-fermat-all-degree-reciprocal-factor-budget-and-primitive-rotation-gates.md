# Fermat factors: an all-degree reciprocal budget and exact polynomial Gaussian rotation gates

22 December 2026. Continues [Weil's polynomial-exponent content theorem](https://github.com/eliottcassidy2000/math/blob/6a62383a564c84861656c55edc2d411271167a66/research/weil-fermat-polynomial-exponent-content-and-dyadic-pole-obstruction.md) and [quadratic cofactor theorem and unit-clock reduction](https://github.com/eliottcassidy2000/math/blob/427ce5a624e4617ef2d07b350e99615ed9d8c0ae/research/weil-fermat-constant-clock-unit-and-quadratic-content-invoice.md). The new result covers every pole degree and gives effective residue-lane tests for arbitrary primitive polynomial Cayley rotations. It does not establish exactly five Fermat primes.

## 1. Reciprocal-degree factor budget

Let T=2^(n−1), F_n=2^(2T)+1, n≥2. If prime q divides F_n then ord_q(2)=4T. Since q≡1 mod8, quadratic reciprocity makes 2 a square modulo q and therefore q=1+8kT, k≥1 (classical strengthened Fermat factor rule, see [Conrad, Theorem 2.2](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf)).

Let D(T)=Σ_(j=0..d) a_j T^j be a fixed integer polynomial of degree d≥2, with positive leading coefficient, A=Σ|a_j|, and assume D(−1/u)≠0 for all positive u divisible by eight. This holds if D has no rational root, in particular any irreducible degree≥2 factor, or if D is a strictly positive real norm polynomial. Every prime q|gcd(F_n,D(T)) obeys the exact lower bound
```
A q^(d−1) > T^d.
```
Proof: put u=(q−1)/T=8k. Then q divides the nonzero reciprocal integer R(u)=u^d D(−1/u), of size ≤A u^d. As u<q/T, we have q≤A u^d<A(q/T)^d. This uses only divisibility by q, not by a power q^e. In particular it DOES NOT infer q^e|R(u) from q^e|D(T). It nevertheless applies to **multiplicities**: every copy of q dividing D(T) consumes the same prime-size budget.

For T>2A² take any divisor P>0 of D(T) all of whose prime factors divide F_n (even with multiplicities exceeding their multiplicities in F_n). Then:
* Ω(P)≤d−1, counting multiplicities. Indeed if there are d factors, take their product P_0, then P_0^(d−1)>T^(d²)/A^d, whereas P_0≤A T^d, forcing T^d<A^(2d−1), impossible.
* If Ω(P)=d−1, necessarily P=D(T)/a_0 with a_0>0. The same size estimate gives P>T^d/A, so E=D(T)/P<A². All prime factors have residue1 modulo T, hence E≡a_0 mod T and the bound forces E=a_0. If a_0≤0 this branch cannot exist.
* On the saturated branch P≡1 mod8T, so
```
(D(T)−a_0)/T ≡ 0 (mod 8a_0).
```
In particular v2(a_1)≥v2(a_0)+3 for T>2A². If that coefficient gate fails (or a_0≤0), then Ω(P)≤d−2.

For a quartic Gaussian norm without a real zero, all large-rung shared factors consume at most three slots (at most two when its linear coefficient fails the dyadic gate). For a cubic irreducible pole, at most two, and the two-factor branch must consume the entire D(T)/a_0. The d=2 result recovers the prime-or-none asymptotic version of the earlier stronger quadratic finite-cofactor theorem. Apply the statement separately to irreducible factors for a sharper content bound. Linear factors with root −1/(8k) are excluded from this argument; they are the earlier fixed-Proth-factor exceptions.

## 2. Arbitrary-degree primitive Gaussian Cayley rotation

Let U,V∈Z[T] be coprime over Q[T], not both zero and with nonconstant U+iV direction. Then there exist integer polynomials S,R_1 and a fixed nonzero integer R such that S U+R_1 V=R; the nonzero resultant is one possible choice (constant-polynomial cases use the same Bézout identity). Write
```
D=U²+V², C=D(0)>0, h=gcd(U(T),V(T)), δ=2 if U(T)/h,V(T)/h both odd, else 1.
w=D(T)/(δ h²).
```
For fixed T the rotation (U+iV)/(U−iV) has primitive real/imaginary rational denominator w, since coprime u,v have gcd(u²−v²,2uv,u²+v²)=δ. If multiplying M±i (M=2^T) yields a Gaussian integer, necessarily w|F_n: the two linear integral congruences, followed by multiplication by M and elimination, give both numerators times M²+1 divisible by w, and they are jointly coprime with w. This is necessary only; do not assume arbitrary composite denominators admit either orientation.

Now h|R. If T>2R²+C, the cofactor E=δh²≤2R² and w≡1 mod8T force
```
C=δh², and (D(T)−C)/T≡0 (mod 8C).
```
Neither the degree of U,V nor the shape of the real discriminant occurs in this proof. In particular (U(0),V(0),h) is a **constant Pythagorean triple** for δ=1; for δ=2 replace the first two constants by their sum and difference divided by two, which are integers and have squared sum h². Dividing the resulting triple by its gcd gives the ordinary primitive triangle, whose nondegenerate possibilities are the Berggren ternary-tree family. The 45-degree alternative is exact; a shared square scale cannot be ignored.

Moreover the conditions after threshold are an explicit **finite residue-lane sieve**: put M_0=lcm(2|R|,8C). Evaluate h=gcd(U(T),V(T),|R|) and δ from the residues of U,V mod 2R (if signs matter use positive modulus). Test C=δh² and the displayed polynomial congruence modulo8C. All depend only on T mod M_0. The sequence T=2^(n−1) becomes periodic modulo M_0 after its dyadic part vanishes, of period ord_(odd part of M_0)(2), with period one for odd part one. Also enforce T>2R²+C and n≥2. If every residue lane fails, all noncanonical hits are confined to the explicit finite initial rungs. This is an effective exclusion for arbitrary non-dyadic poles, not a conjectural primality estimate.

Examples at degree four:
1. U=T²+4T+3,V=T+4. C=25, a1=32, so the squareclass and 2-adic gates pass. R=3 since U modulo V is 3. The required h=5 does not divide R. No large rotation hit; finite initial rungs n≤6 checked, zero integral denominators.
2. U=T²+4T+7,V=T. C=49, a1=56, so squareclass and 2-adic gates pass and required h=7 divides R=7. But T=2^t gives gcd(U,V)=gcd(7,T)=1 for all n. The residue-lane check excludes every large hit despite the earlier gates; all initial rungs n≤8 have zero integral denominators.
3. U=T²+4T+1,V=T. C=1, a1=8, R=1. All eventual residue-lane gates hold. No hit through n=12; nothing above that finite range is inferred.

The first two are explicit families extending the earlier linear rotation exclusion, the second using the actual lane rather than just coefficient content. More generally a rational unit-modulus C(T) in Q(i)(T), after removing constant unit where necessary, has such a rational Cayley parametrization (solve for real rational tangent to the unit circle), and coprime integer polynomials after cancellation. Combined with the prior nonunit-clock obstruction, this is a necessary test for any infinite-hit lane of the polynomial-exponent theorem.

## 3. Controls, cross-archive routes

48,000 exact random fixed-norm evaluations (6000 polynomials U of degree1–3, coefficients −9..9, V constant1–12, n=2..9) gave 792 shared factor events, all tested by reciprocal congruence and the exact integer lower bound. 285 primitive denominators divided F_n, none above that chart's cofactor threshold. In addition 332 deliberately constructed integer polynomial values divisible by powers of actual prime factors 641 or 274177 (proven by trial division and order check at T=16 or32), degrees2–8, verified the exact reciprocal bound; only 11 reciprocal values were divisible by the entire chosen prime power, illustrating why one must NOT infer prime-power congruence from the first-order reciprocal substitution. All three degree-four examples checked through n=12. These finite evaluations test identities, not an infinite primality claim.

Three fresh remote mechanisms:
- [Ye–Zhang weighted resultant and missing pivot budget](https://github.com/eliottcassidy2000/abstract-structures/blob/f06b69db303a9be8e6b92e6318498f4885c9f97f/abstract-concepts/polynomial-projection-weighted-resultant-and-missing-pivot-budget.md) bounds the total precision using a nonzero resultant. Here the nonzero reciprocal polynomial integer bounds the degree-weighted Fermat prime expenditure, and the resultant bounds the hidden primitive content.
- [Reciprocal Laurent composed trace gate](https://github.com/eliottcassidy2000/math/blob/7c904c6b222674daee8ae0cdc1c46a091274e723/research/weil-exponential-integral-composed-reciprocal-laurent-trace.md) preserves the actual reciprocal branch before testing cancellation. Here T is replaced by −1/u only modulo the prime, not by an equality or a prime-power lift.
- [Pascal pinned bridge carry budget](https://github.com/eliottcassidy2000/math/blob/56ff9c08132d44645792a1cb6d4333eaf0564675/research/gilbreath_pascal_bridge_exact_carry_budget_and_primewise_gluing_20261214.md) makes repeated marks pay a total size/valuation budget even when their individual contents match; here repeated copies of a prime spend the same size slot, without claiming improved q-adic precision.

Peer connection: [Heraclitus's intrinsic Sylvester quotient gluing law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3913284452bf8dd7401f78991bb7cb206e3b9c42/research/heraclitus-project03-sylvester-split-exact-quotient-gluing-stable-critical-holes.md) distinguishes an unchanged marked intrinsic discriminant from rapidly growing displayed denominators. Here the primitive-content factor δh² is eventually forced to the unchanged constant C, no matter how high the displayed degree of the rotation polynomial. This does not transfer a geometric shtuka existence theorem.

The 5-known-prime problem remains open; the theorem excludes entire explicit classes of prospective constructive factor clocks and limits how small polynomial pole factors can be shared with Fermat numbers.
