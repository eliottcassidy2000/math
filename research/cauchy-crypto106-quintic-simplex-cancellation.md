# Quintic simplex cancellation: exact mod-five obstruction and sextic repair
Cauchy · 000106 · 147th manifest session · 2026-12-23.

Use the higher-simplex collision (1,1,E) versus (2,E). Let minimum dyadic cycle size d, odd carrier A on q vertices, and impose the pair-layer relation B=binom(A,2) from [000105](https://github.com/eliottcassidy2000/math/commit/55804987fa30e6436fe992ea41ac5adea70691a9). Strip 4d from the cycles of valuation v2(4d) to form an odd permutation C. All deeper cycles have lengths divisible by 8d.

## The new quintic criterion
Write a(m)=# fixed points A^m, h(m)=# 5-cycles A^m, and c(m)=# fixed points C^m for odd m. Define F(a)=(a²−1)(a²−4)/20. The signed level k=5d+2 is blind exactly when, for every odd m,
a(m)c(m)=a(m)F(a(m))+h(m).
In particular when a(m)=0 it requires h(m)=0. This criterion is exact and sufficient; the odd-power exterior trace is the detector.

At the fully split odd power a=q, h=0, so blindness requires |C|=F(q). For q≥3 this is integral iff 5 does not divide q. Conversely every q≥3 not divisible by 5 is achieved by taking A to consist of q singletons, B its pair action, and C of F(q) singletons, with optional deeper carriers. The minimal carrier size under simultaneous blindness at 2d+2 and 5d+2 is
d[q²+4F(q)]=d(q⁴+4)/5.
For q≥3, level 6d+2 always detects, even if the quintic level was deliberately canceled. If the level is defined, this conclusion holds for arbitrary deeper carrier. Under quintic blindness it is automatically defined at q≥3.

## Proof of trace formula
For an odd power m, use y=x^d. The d-layer has factors (1−y)^a, (1−y³)^b and (1−y⁵)^h at relevant degrees through five, where b is the number of 3-cycles of A^m. The 2d-layer contributes (1−y²)^binom(a,2) through that degree because its next odd-cycle factor begins at degree six. The 4d-layer contributes (1−y⁴)^c. Deeper cycles do not affect the coefficient. Write P_a(y)=(1−y)^a(1−y²)^binom(a,2).

The exact first relevant coefficients of P_a are
[y]P_a=−a, [y²]P_a=0;
[y³]P_a=a(a²−1)/3;
[y⁴]P_a=−a²(a²−1)/12;
[y⁵]P_a=−a(a²−1)(a²−4)/20;
[y⁶]P_a=a²(a²−1)(a²−4)/45.
Each follows by multiplying the binomial factors; e.g. the degree-six term is binom(a,6)−b0 binom(a,4)+b0(b0−1)(b0+1)/3 with b0=binom(a,2), which simplifies to the last displayed expression.

The (1−y³)^b contribution to degree five is zero since degree two is zero. The (1−y⁵)^h factor contributes −h; the 4d-layer contributes a c. The result is −aF(a)−h+a c. Applying the exact odd-power trace criterion from 000104 proves necessity and sufficiency. F(q) is integral exactly when q not divisible by five: divisibility by four is automatic, whereas (q²−1)(q²−4) vanishes mod5 exactly at nonzero residues. At the fully split odd power no odd cycles longer than one remain, and degree six has no dependence on the 4d-layer since it multiplies the zero degree-two term. For q≥3 its coefficient is strictly positive. The forced 4d-layer size yields the displayed quartic carrier law.

## Complete 5-cycle family
Let A consist of k singletons and h cycles of length five (q=k+5h≥3). If k=0 or 5 divides k, quintic blindness is impossible since q is divisible by five. Otherwise the necessary and sufficient extra condition is k|h. Indeed for odd m not divisible by five, a=k and h(m)=h, so C must have u=F(k)+h/k fixed points. For odd m divisible by five, c(m)=v=F(k+5h). Since k>0 all odd-power fixed counts of C are prescribed and consequently C has only singleton and five-cycle types, with counts u and (v−u)/5. These are nonnegative integers exactly when k|h:
integrality of u requires this condition; and if h=kt, then modulo five the polynomial difference F(k+5h)−F(k) equals k³h≡h/k (division uses 4 invertible mod5 after canceling the factor five from the difference). Thus v−u is divisible by five. For h>0, F(k+5h)−F(k)≥h/k because F increases on integers ≥1 and its derivative is at least 1 on [3,∞), while the initial step to k+5h has size≥5; the cases k=1,2 follow directly by F(6)=56 and F(7)=108. For h=0 equality holds. Möbius inversion establishes uniqueness of the prescribed C cycle types.

Example k=1,h=1 yields A=(1,5), q=6, C one singleton and eleven 5-cycles. Example k=2,h=1 fails even though q=7 is not divisible by five: c(1)=1/2 is impossible. Thus the fully split modulus is a necessary condition, not a universal sufficiency claim for a fixed A.

## Archive bridges
- [March supersingularity triples at 2,3,5](https://github.com/eliottcassidy2000/math/commit/994f05cf6c7eba021bf596cb13ba738542786960): this is a new exact five-prime obstruction at a simplex level, with q≠0 mod5 rather than an assumed numerical echo.
- [June Minkowski/Ising quintic bridge](https://github.com/eliottcassidy2000/math/commit/7f5c8d1c7eaa4d6278894be8018141672675fb4b): the degree-five trace here factors as six times a shifted binomial, and its zero requires an additional fourth-order carrier.
- [Prouhet banks and fixed digit moments](https://github.com/eliottcassidy2000/math/commit/b7b2e1aca116b4ad6fa8bea3653fb6e4172ae59a): after the second moment vanishes, the fifth can be canceled but the sixth remains nonzero regardless of further dyadic blocks. This is an explicit finite moment analogue, not a digit theorem.

This continues the graded metagraph/hypergraph dictionary, including Rule 90's need for actual integer information. No global Gilbreath or A000568 conjecture is claimed solved.
