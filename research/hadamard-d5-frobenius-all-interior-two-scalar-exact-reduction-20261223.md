# Exact two-scalar reduction of all remaining unrestricted d5 Frobenius variance (pass 169)

Directory 000108: operational technology excluded. Independent continuation of [global boundary/interior phases](https://github.com/eliottcassidy2000/math/commit/318102e182b769e5f6ce7db87d853eb21b8671ef). For B=|beta|²<15/4 (K=9/B−2>2/5), reduce the ENTIRE remaining rank-two complex projection optimization to a two-real-scalar explicitly algebraic minimum, with no relaxation gap. First derive the sharp centered third-fourth moment frontier, not simply inequality.

## Exact five-coordinate moment frontier
For u∈R^5, p1=0,p2=1, set h=|p3|, q=p4. Possible h range 0..3/sqrt20, maximum by Lagrange derivative quadratic (two distinct levels, counts1/4 maximize). The exact minimum q given h is:
- Branch I: a∈[0,1/sqrt30], h=(3/2)a(1−10a²), q=1/4−a²+15a⁴. Attaining multiset two each at roots of t²−a t+(6a²−1)/4, and singleton −2a (overall sign may reverse).
- Branch II: b∈[1/sqrt20,sqrt(2/15)], h=(3/2)b(3−20b²), q=1/2+6b²−60b⁴. Attaining multiset three copies b and two roots of t²+3b t+6b²−1/2, with sign reversed to make p3 positive.
Each branch monotone in h (I increasing from0 to1/sqrt30, II decreasing from3/sqrt20 to1/sqrt30), so q_min(h) uniquely defined.

Proof: minimize p4 at fixed p1,p2,p3. Unless <=2 distinct levels (gradient degeneracy), multiplier equation cubic with positive leading coeff. Three roots a0<b0<c0 have middle multiplicity exactly1; repeated middle opposite perturbation preserves all three constraints to first order and gives negative constrained Hessian. Thus extreme multiplicities 2,2 or1,3 or3,1. For 2,2, mean gives middle −2s with extreme sum s; norm fixes product (6s²−1)/4. Order gives |s|<=1/sqrt30. Compute moments -> I. For 1,3, repeated upper b must be positive, other roots sum−3b, norm fixes product6b²−.5. Discriminant>=0 and middle<=b give exactly b²∈[1/20,2/15]. Compute moments -> II. The 3,1 case is sign reversal. Two distinct values necessarily counts2/3 or1/4, endpoints of branches. All candidates in each h regime thus one explicit profile, proving minimum and classification. This extends previous p4+p3²/2 inequality to entire exact boundary.

## Two-scalar exact minimum

Retain notation E symmetric zero-diagonal edge minor matrix, p=E1, sum edges1, x=e−.1. Objective F=||x||²+C'||A0 x||², C'=(K−1)/3, positive metric (A0 unsigned K5 incidence). Any feasible projection has E rank<=4 and null v. Relax to real symmetric E (not initially enforcing positivity) and unit v with

    p·v=0, v^T E v=0, sum e=1.

Put s=sum v_i >=0 (reverse sign), z=s²<5, t=1−z/5, centered unit u=(v−s/5)/sqrt(t). Choose h=|p3(u)|>=0. In prior dual calculation the least possible F with fixed v and constraints is EXACTLY Bessel bound, since metric-dual equality attained by linear combo of two orthogonal dual constraints. It is

    L_K(s,h,q) = 4K z/(75t)
       + [ (5+3z)/100 − (2 s sqrt(t)/15)h ]²
          / [t² (13/24−1/(15K)−(5K−2)q/(6K)−h²/(3K))].

The sign of p3 may be chosen positive to minimize absolute numerator for s>=0. Since K>2/5, denominator decreases in q, so global minimum over u uses exactly q_min(h) from two branches. If denominator zero use the limiting feasible case (orthogonal constraint pairing must vanish); otherwise formula positive. Therefore relaxed optimization reduces to one s (or z) and one branch parameter a or b, on explicit intervals, no graph/class sampling.

**No relaxation gap** in the entire interior regime K>2/5. Take baseline E0 with all off-diagonal .1; it has exactly one positive eigenvalue and is strictly negative on p0-perp. Any E satisfying scalar constraints for unit v⊥p has a nonnegative Rayleigh value on p-perp (zero along v), so along straight segment E0→E the Schur complement on complement of 1 reaches singularity at or before E. Objective scales as squared segment parameter. At the first singular point E* still has exactly one positive eigenvalue and all others nonpositive. If an offdiag entry of a minimizing E were negative or zero, segment to E0 first hits a zero edge at objective at most relaxed minimum, contradicted by universal zero-edge relaxed lower bound of pass164 (which applies even without rank constraint) AND already constructed feasible interior strictly below that boundary for every K>2/5 (pass167). Thus relaxed minimizer has all entries positive. Taking first singular point cannot increase objective; it is another relaxed feasible (null vector). At E*, G=pp^T−2E* PSD rank<=3 (Schur complement), diag p², G1=0, p positive. This is an actual weighted Bloch projection with exact prescribed e. Thus infimum over these two scalar branch parameters equals unrestricted global optimum. Compactness follows from positive definite objective bounding x, unit sphere for v.

For any interior parameter K, this is an exact small algebraic optimization. Closed-form evaluation in B<3.45538... remains to be carried out; we have now replaced original Grassmannian search by a two-variable explicit polynomial frontier with a rigorous reverse lift, rather than simply bounding it.

## Atlas roots
- [Beta moment fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md): sharp moment curve instead of independent moment bounds.
- [Pinwheel factor seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-pinwheel-seams-and-factor-pairs.md): scalar coordinates plus a reverse realization, not just a relaxation.
- [Asymmetric plateau fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/asymmetric-two-sided-plateau-counter-fiber.md): competing signed sectors split at actual boundaries.

Gauss's 11-site aligned Hamilton bands show higher run data matters. Here the two root multiplicity branches are precisely the additional named data behind the Frobenius variance. No arithmetic shtuka existence or GRH is deduced.
