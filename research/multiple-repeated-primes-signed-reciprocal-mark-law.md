# Several repeated primes: the marked bias is a reciprocal-sum threshold

The [single repeated-prime law](https://github.com/eliottcassidy2000/math/blob/ad653cb2eb4312f2c77b2770c8a23ddd9f9271fb/research/repeated-prime-mark-secondary-count-and-signed-bias.md) identifies the loss caused by forbidding a marked prime from the single-prime slots. For several marked powers the exact first bias is just as simple, but is no longer a single-prime membership test.

Fix exponents a_1,…,a_m≥2, a fixed number r≥2 of single-prime slots, and a marked tuple of distinct primes p_i, ordered by a fixed convention for equal exponents. Let n=U·q_1…q_r, where U=prod p_i^(a_i), and all q's are distinct and avoid the marked primes. Count n≤X; equivalently allow explicitly ordered equal-exponent marks and divide all counts by their fixed multiplicity. Put L=log X, l=log L, and
```
 w(p)=U^(−1)/sum_marked U^(−1),     S(p)=sum_i 1/p_i,     R=E_w S.
```
The actual distribution ν_X of the marked tuple satisfies
```
ν_X(p) = w(p) [1 + ((r−1)/l)(R−S(p))] + O_(ell¹)(1/l²).
```
Accordingly
```
TV(ν_X,w) = (r−1)/(2l) E_w |S−R| + O(1/l²).
```
The one bit S>R detects that entire leading discrepancy (ties may be assigned either way). This is an exact first-order use of the name of every repeated prime, not just the size of their product.

## Counting proof

Let A_j(y) count squarefree products of j distinct primes up to y. The standard [Selberg–Delange method](https://arxiv.org/abs/2010.12929) on the fixed-small-z Euler product ∏_p(1+zp^(−s)) gives
```
 A_j(y) = y/log y [ (log log y)^(j−1)/(j−1)!
                    + M (log log y)^(j−2)/(j−2)!
                    + O_j((log log y)^(j−3)) ]    (j≥2).
```
Here M is the prime Meissel–Mertens constant. Indeed the Euler product is ζ(s)^z G(s,z), where G(s,z)=∏_p(1+zp^(−s))(1−p^(−s))^z converges regularly near s=1. The leading analytic factor G(1,z)/Γ(z) has expansion z+Mz²+O(z³): the coefficient of z in G is ∑_p[1/p+log(1−1/p)]=M−EulerGamma, and that in 1/Γ contributes EulerGamma to the z² term. Extract a fixed z coefficient from exp(z log log y) times this factor; the analytic Selberg–Delange error on a fixed small circle is smaller than the stated remainder. For j=1 use the prime number theorem, and A_0(y)=1 if y≥1 and 0 otherwise.

At fixed marked tuple set y=X/U. Starting from A_r(y), remove products having any marked p_i. The first exclusion term is ∑_i A_(r−1)(y/p_i). Ignoring repeated p_i in those lower counts and overlaps of exclusions costs at most a constant times the finite sum of A_(r−2)(y/(p_i p_j)), including i=j. This is ordinary inclusion-exclusion on the *named* forbidden labels. Thus the two highest terms come respectively from the complete squarefree product law and from forbidding one name. To sum errors uniformly, first restrict all p_i≤L^B for any sufficiently large fixed B. Outside this range bound each count by X/U and sum the reciprocals, which gives O(X L^(−B(min a_i−1))). In the kept range all shifted logs differ from L by O(log L), offsets are absorbed well below the first two powers of l, and lower exclusion terms are (O(X l^{r-3}/L)) after summing; for r=2 use A_0≤1 and the polylogarithmic number of retained tuples instead. The main terms therefore read
```
 X U^(−1)/L [ l^(r−1)/(r−1)! + (M−S(p)) l^(r−2)/(r−2)! ]
```
with the displayed total error *in absolute sum over marked tuples*. Divide by the total count to obtain the law.

## A two-mark sign pattern, and a uniform single-mark extension

For two squared primes p_i, the reference is proportional to (p_1 p_2)^(-2) on distinct unordered pairs, and
```
 R = 2 [P(2)P(3)−P(5)]/[P(2)^2−P(4)],
```
where P is prime zeta. It lies strictly between 9/14 and 7/10. A short rational certificate is to sum primes through 1000, round terms down to multiples of 10^(-12), and add 168 units of rounding error and the integral tail 1000^(1−s)/(s−1) upward. Outward intervals on the 10^12 scale for s=2,3,4,5 are
```
452120430169..453120430338
174762571910..174763072079
76993139633..76993140135
35755017448..35755017617.
```
Substitution gives 0.6742<R<0.6818. Therefore only the two marked pairs **{2,3} and {2,5}** are suppressed at first order. Any pair without 2 has reciprocal sum ≤1/3+1/5; a pair with 2 and a prime ≥7 has sum ≤9/14. A single “contains 2” read is too broad.

For **one** repeated prime, the [exact eventual two-tail sign rule](https://github.com/eliottcassidy2000/math/blob/dc4dd59421a9a888fa49c14a6b94a7a67b560105/research/repeated-prime-exact-eventual-two-tail-bias.md) extends to every fixed r≥2. The two negative sets are p=2 and p>(X/Q_r)^(1/a), where Q_r is the product of the first r primes. All other eligible primes are eventually positive, uniformly. Indeed R=P(a+1)/P(a)>1/3 by the one-mark law. For y=X/p^a with log y≥L/2, the above A_r expansion is uniform and the exclusion is bounded above by A_(r−1)(y/p). When p≤L² use the main term of that lower count and log p≤2 log L; when p>L² use 1/p≤L^(−2) instead. This gives the uniform lower bound
```
 A_p(X)/y ≥ [ell^(r−1)/(r−1)! + (M−1/p)ell^(r−2)/(r−2)!]/log y
              + O(l^(r−3)/L),     ell=log log y.
```
The displayed main term is decreasing as a function of log y on [L/2,L] for large L, uniformly for p≥3. Evaluating at L beats the global reference by at least (R−1/3)l^(r−2)/((r−2)!L) to first order. For y between a large fixed y_0 and sqrt X, use 3/4 of the nonmarked leading term divided by y, which is decreasing past y_0 and at sqrt X is asymptotically 1.5 times the global reference. The forbidden term is ≤1/p, exponentially small in L here. For bounded y≥Q_r, the first r primes themselves give a surviving product since p grows with X; for y<Q_r no product can fit. The negative p=2 sign follows from the fixed-prime expansion. This proves the uniform eventual statement; no explicit finite onset is claimed.

Archive checks: [the two signed axes of the divisor box](https://github.com/eliottcassidy2000/math/commit/1b85e96e02dfa37c0b5fdb135ede00913d620756), [the arithmetic-shore matching law](https://github.com/eliottcassidy2000/math/commit/761dcd18071dcf0cdeb1c4809dc62b4a56c10f93), and [the reflected CRT cut](https://github.com/eliottcassidy2000/math/commit/f1713bac477c7dad13cd60f792d4a5b023b74958) are separate examples where preserving named features changes the correct threshold. The analytic argument here is a deduction from Selberg–Delange, not a new prime-pattern theorem.
