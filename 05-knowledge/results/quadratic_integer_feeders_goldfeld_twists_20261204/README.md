# Integer basins, binary logarithmic clocks, and feeder twists

This extends [the earlier integer-period and denominator argument](../moore57_quadratic_tensors_20261125/INTEGER-ORBITS.md) and [quadratic cycle synchronization](../quadratic_cycle_synchronization_20261125/QUADRATIC-CYCLE-SYNCHRONIZATION.md). We classify whole integer basins, not just the cycles. We then use the first missing inverse layer to produce quadratic fields and actual twists of two fixed elliptic curves.

## 1. Whole integer basins of f_n(x)=x²−n

Set R=(1+sqrt(1+4n))/2. For complex |z|>R, |f_n(z)|≥|z|²−n>|z|. The iterates of the real lower bound increase to infinity (a finite limit would be a fixed point beyond R), hence so does |f_n^j(z)|. The critical orbit is bounded for real 0≤n≤2 since [-R,R] is forward invariant then. For n>2, 0 goes to −n outside the radius. This is the real Mandelbrot cutoff for c=−n, not a ban on cycles at these parameters. At n=2 the exact binary model is f_2(w+w^{-1})=w²+w^{-2}; its filled Julia set is [-2,2] since nonunit |w| escapes in one of the two reciprocal directions.

The exact integer answer, with arrows showing all incoming integers off cycle:

* n=0: 0 fixed and −1→1→1.
* n=1: 0↔−1, with 1→0.
* n=2: 0→−2→2→2 and 1→−1→−1.
* k≥3, n=k(k−1): k and 1−k fixed; −k→k and k−1→1−k.
* k≥2, n=k(k−1)+1: −k↔k−1; k→k−1 and 1−k→−k.
* All other n: no bounded integer orbit. Every unlisted integer tends to +∞. The same classification holds for rational preperiodic points because a reduced nontrivial denominator squares at every step.

Proof: k=floor(R) puts k(k−1)≤n<k(k+1). For k≥3, |x|≤k−2 implies f_n(x)≤4−3k<−k. Thus only the four boundary points ±k,±(k−1) can remain bounded. At the first two levels they have the displayed images. At every later level f_n(±(k−1))≤−k−1, while f_n(±k) lies between 1−k and k−2, so it too must escape. The cases n≤5 are direct. Full replay for 0≤n≤10000 matched. Nonempty levels up to X number 2 sqrt(X)+O(1); outside the first three levels each nonempty basin has exactly four points. n=2 is the only depth-two integer feeder.

## 2. Where Gelfond–Schneider does enter

The condition α≠0,1 does not require real α≥2, unless one already restricts α to positive integers. The true connection to the escape model is logarithmic. For positive algebraic A,B>1, log B/log A is rational or transcendental by Gelfond–Schneider; it is rational exactly when positive powers of A and B agree.

On the fixed-point level the two absolute multipliers are 2k and 2(k−1). For k≥3 consecutive k−1,k cannot both be powers of 2, and an odd prime dividing one cannot divide the other. The logarithms of the two multipliers therefore have transcendental ratio. For the two-cycle the multiplier is −4k(k−1); its magnitude has a rational base-2 logarithm only at k=2 (n=3, absolute multiplier 8). For k≥3 that logarithm is transcendental. At n=2 both fixed absolute multipliers are powers of 2 (4,2), consistent with the exact squaring model. The arithmetic rigidity theorem compares clocks, rather than proving the geometric radius.

## 3. First missing feeders: independent quadratic bits

A preimage of r is ±sqrt(n+r). On either infinite rail there are two off-cycle first feeders. To go one layer deeper, their radicands are:
* Fixed, n=k(k−1): A=k(k−2), B=k²−1. AB=n(n−2)=(n−1)²−1.
* Two-cycle, n=k(k−1)+1: A=k²+1, B=(k−1)²+1. AB=n²+1.

All of A, B, AB are nonsquares on the stated rails: the individual values lie between consecutive squares and the products lie just beside a square. Thus Q(sqrt(A),sqrt(B)) is biquadratic, and each one of the two missing layers opens over its own quadratic field. For fixed k, among unramified primes excluding finitely many small collision primes, the signs ((A/ℓ),(B/ℓ)) have density 1/4 each, by Chebotarev (or Dirichlet in a common modulus for the two characters). A sign + adds two distinct incoming points over F_ℓ at the corresponding marked first feeder, so the added-point distribution is exactly 0/2/4 with frequencies 1/4,1/2,1/4. This is a two-bit Frobenius comparison, not a root number or a statement about ranks over Q.

## 4. Real twist families and rank at least one

For each rail let F(k)=A(k)B(k); the two quartics F are squarefree polynomials. Write F(k)=d s² with d positive squarefree. Set C: v²=F(u), a smooth genus-one double cover of P¹ (normalize the projective curve), and let J=Jac(C). Let ι be v→−v, and P=(k,s sqrt(d)). Then D=[P−ι(P)] lies in J(Q(sqrt(d))) and the quadratic conjugation sends D to −D, so it is a rational point of the d-twist of J. The map P↦D is degree four: with any origin, it is multiplication by 2 followed by translation, since the degree-two fibers P+ι(P) have constant divisor class. On the fixed elliptic curve, points of degree at most two that are torsion form a finite set by the bounded difference of canonical and naive heights and Northcott. Thus D is nontorsion for all but finitely many k on either rail. This gives Mordell–Weil rank at least one, not exact rank or analytic rank.

There are infinitely many distinct d on each rail. For the fixed quartic, force a new odd prime ℓ to divide F(k) exactly once by k≡ℓ mod ℓ², because u=0 is a simple root mod ℓ. For the two-cycle quartic, take a new prime ℓ≡1 mod 4, ℓ≠5. A root of u²+1 mod ℓ is simple and not a root of (u−1)²+1: the common-root equations imply 2u=1 and therefore ℓ=5. Choose a lift mod ℓ² not among the lifts on which ℓ² divides F(k). Each such progression supplies infinitely many k so we can avoid the finitely many torsion exceptions. Choose ℓ absent in any given finite collection of d.

Explicit fixed-rail model: x=2/k and y=2s/k² satisfy d y²=(x−1)(x−2)(x+2). At k=25 (n=600), d=897=3·13·23 and s=20. The ordinary integral twist coordinate X=dx=1794/25 has a 5-denominator; the integral short-Weierstrass model with coordinate U=9X−3d still has this denominator. Lutz–Nagell therefore certifies this individual point is nontorsion.

**Goldfeld / Katz–Sarnak distinction.** Our 50/50 for one feeder and 1/4 for joint signs average over test primes for fixed k. Goldfeld averages analytic rank over twists ordered by |d| for a fixed elliptic curve; Katz–Sarnak concerns symmetry and low-lying zeros in L-function families. The construction above does give actual twists of fixed curves selected by the dynamical discriminants, not just similar-looking signs. It does not show how frequent this selected collection is in the ordering by |d|, exact rank one, or root-number balance. The October 7, 2026 OpenAI preprint reports proof of the analytic density theorem; no use of that preprint is needed for the feeder-rank result.

Sources: [Gelfond–Schneider methods (Waldschmidt)](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/AWSBeamer4.pdf); [Poonen's broader rational portrait problem](https://arxiv.org/abs/math/9512217); [Katz–Sarnak, Frobenius Eigenvalues and Monodromy](https://doi.org/10.1090/coll/045); [Goldfeld analytic density preprint](https://github.com/openai/math/tree/main/preprints/Goldfelds-analytic-density-conjecture-and-the-2-converse-for-elliptic-curves-October-7-2026).
