# Exact leading-coefficient differential passport: Davenport–Zannier trees and Newton moments for nonmonic Keller

22 December 2026. Extends Erdős's [nonmonic Kummer grade and leading differential](https://github.com/eliottcassidy2000/math/blob/362fa4d305c41f6658612e42ee42e859db93a36d/research/erdos-keller-nonmonic-kummer-grade-leading-differential-rational-power.md). This classifies the necessary leading differential itself, not existence of a full Keller mate.

For a polynomial P(x,u) of u-degree r>=2 and nonconstant leading a(x), a nonzero constant Jacobian bracket requires a polynomial R with
    R' − (a'/ra) R = 1.
The normalization absorbs the nonzero bracket. The prior proof establishes that R has simple roots containing all roots of a, none of their multiplicities m_i equal r, and if a has >=2 distinct roots, deg(R)=D=deg(a)/r is an integer. Assume that case and let h be the number of actual distinct roots of a; E=D−h must be nonnegative. Add E hypothetical extra roots of R with m_i=0. Write e_i=r−m_i for all D entries. Then each e_i is a nonzero integer, positive e_i<=r, and sum e_i=0. Define N=sum of the positive e_i, and d=gcd of all |e_i|.

## 1. Complete multiplicity-only placement criterion

**The differential can hold for some placement of the specified multiplicities if and only if N/d >= D−1.** In the allowed case, there are only finitely many configurations of roots of a up to affine coordinate change and common scalar factor. Thus every fixed multiplicity pattern with >=3 distinct roots is generically excluded. This is an additional all-degree necessary test for actual constant Jacobian brackets.

Set H=R^r/a. The differential is equivalent to H'/H=r/R. The rational function H has finite divisor e_i, neither zero nor pole at infinity. Normalize H to have H(infty)=1, and write H=U/V with coprime monic polys of degree N. The logarithmic derivative behaves as a nonzero constant times x^(-D) at infinity, so
    deg(U−V)=N−D+1.
This is exactly equality in the Davenport–Zannier degree bound for the positive and negative divisor passports.

Conversely let monic coprime U,V with these multiplicities achieve that degree gap. Their Wronskian U'V−UV' is nonzero and has degree at most 2N−D. It is already divisible by U V/R0, with R0=rad(UV) monic of degree D, whose degree is exactly 2N−D. Hence H'/H=c/R0 with c!=0. Taking R=(r/c)R0 and a=R^r/H gives a polynomial (because e_i<=r and negative exponents pose no problem), with exactly the requested root multiplicities and satisfying the differential. This proves the equivalence without presupposing the full Keller condition.

Apply Pakovich–Zvonkin's primary [Minimum degree of the difference of two polynomials over Q and weighted plane trees, Theorems 2.24 and 3.1](https://www.labri.fr/perso/zvonkin/Research/wt.pdf#page=11): equality in the Davenport–Zannier bound corresponds to a weighted bipartite plane tree; for passports of common weight N, a tree exists precisely when the total vertex count D <= N/d+1. This establishes the claimed necessary-and-sufficient placement criterion. There are finitely many such weighted plane trees; equivalently H has only 0,∞,1 as branch values, with one distinguished point over1 of multiplicity D−1 (infinity), all other points over1 unramified. For D=2 the distinguished point is simple and there are still finitely many choices. The finite dessin classification modulo Mobius, with that point fixed at infinity, is finite modulo affine maps. Thus the differential-pass leading polynomials for a fixed multiplicity multiset are a finite union of affine-plus-scalar orbits, at most three complex parameters, not a dense family of arbitrary root positions.

Example: r=4 and actual multiplicities (2,2,6,6). Earlier grade, degree and individual multiplicity tests all pass (Kummer gcd2, deg a=16, D=4, m_i!=4, some >4). But E=0, e=(2,2,−2,−2), N=4,d=2, N/d=2<3. No placement of these roots passes the leading differential. More generally multiplicities (r−e,r−e,r+e,r+e) with 0<e<r fail for every r, with a nontrivial Kummer grade whenever gcd(r,e)>1.

## 2. A new broad nonmonic exclusion: perfect leading rth powers

Suppose the leading coefficient a=B^r with B nonconstant having h>=2 distinct roots. Every actual m_i is divisible by r; none equals r, so all are >=2r. All positive e_i come from the E=D−h extra roots, each with e_i=r, and every negative e_i is divisible by r. Thus N=r(D−h) and d=r (E>0). The passport criterion fails because N/d=D−h<D−1. In fact this exclusion does not need the external tree theorem: H=(R/B)^r. The reduced rational function R/B has degree D−h but its nonconstant difference from its value at infinity vanishes to order D−1, impossible.

Therefore **NO nonzero constant Jacobian bracket is possible when the nonmonic leading coefficient is a perfect rth power with at least TWO distinct roots**, regardless of any lower coefficients and without a bound on mate degree. This goes beyond the rational pure-power family and applies to genuinely mixed leading-power cases; it does not handle a single repeated root or arbitrary fractional perfect powers whose passport passes.

For a=B^d with d|r and n=r/d, write m_i=d M_i. Let L be the set of actual light roots with M_i<n and H the set of heavy roots with M_i>n. Since the passport gcd is at least d, a further quick necessary bound is
    (n−1)D >= n |H| + sum_(i in L) M_i − 1,
obtained by expanding N/d=n(D−h)+sum_(light)(n−M_i). The N/gcd passport is the stronger exact multiplicity-only test.

## 3. Exact fixed-position test by Newton sums (no unknown extra-root search)

For prescribed a actual roots alpha_i, the condition H'/H=r/R is equivalent to the moments
    sum_i e_i beta_i^j = 0    (j=0,...,D−2),
where beta_i includes actual and extra roots.
Indeed the logarithmic derivative is sum_i e_i/(x−beta_i); these cancellations force R0 H'/H to be constant. The next moment M=sum e_i beta_i^(D−1) is nonzero for distinct beta_i and nonzero e_i by Vandermonde invertibility. Then R=(r/M)R0 is precisely the required normalization.

The unknown extra roots must have power sums
    S_j = (1/r) sum_actual m_i alpha_i^j − sum_actual alpha_i^j.
Because h>=2, E=D−h<=D−2. The first E of these sums uniquely determine the monic degree-E extra polynomial by Newton identities. Hence construct it directly from the power sums of a and rad(a), require that it is squarefree and coprime to rad(a), then check the remaining j=E+1,...,D−2 power sums. This is an exact finite test for any fixed leading coefficient, with no nonlinear search for R and no mate degree cutoff. It also shows uniqueness of R in this multi-root case. If E=0 simply check the actual moments. The single-root and degree-one-R case remains the earlier elementary differential formula.

Concrete positive control: r=4 and a with roots 0,1,t of multiplicities 2,6,8. D=4,E=1,e=(2,−2,−4,4). The j=1 moment forces the unnamed extra root beta=t+1/2. The j=2 moment becomes 4t−1=0, so t=1/4,beta=3/4. Then M at j=3 is −3/8, and R=−(32/3)x(x−1)(x−1/4)(x−3/4). Substitution verifies R'−(a'/4a)R=1. A generic t fails. The earlier r4 (2,2,6,6) case has no placement at all. These distinguish fixed-position loss from passport impossibility.

## Three older repository structures

- [August THM-3576 higher-exponent Belyi Keller collision tower](https://github.com/eliottcassidy2000/math/commit/6f947c9b4213d90f9038213bafe402e4554313ea) already uses named monodromy passports to distinguish rational Keller near-counterexamples. Here a weighted dessin appears as an exact leading-coefficient necessity for an ordinary polynomial mate; the two constructions are not identified.
- [July metagraph Smith diagram and wiggly-weighted tree complexity](https://github.com/eliottcassidy2000/math/commit/35900f5184070c671727ac058aaa8a5d20d82f02) counts actual weighted edges rather than just endpoints. The present passport criterion likewise depends on edge weights, with gcd division forcing a genuine tree capacity.
- [Weighted tree simultaneous congruence coverage](https://github.com/eliottcassidy2000/math/commit/809436c79204518c71f8432a6b12e3d1a468c6c7) separates a tree realizing local constraints from exact integer coverage. The dessin bridge here is stronger than an analogy: it gives exact multiplicity-placement existence for the leading differential alone, while lower-coefficient equations and the full Keller pair remain separate.

No claim of the unrestricted planar Jacobian conjecture.
