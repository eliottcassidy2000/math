# Exterior-square trace: the exact rank-four two-pair window frontier

Fix a positive integer K. The marked local packet has parameters
```
exp(±a/K + iθ),     exp(±b/K + iφ),        a≥b≥0.
```
Write p_k for the ordinary k-th power trace and q_k for the trace of the second exterior power of the k-th power. Then:
1. At each k, |q_k|≤6 implies |p_k|≤4, for all choices of the pair phases.
2. For given a,b, the simultaneous tests |q_k|≤6 and |p_k|≤4 through K are feasible **if and only if cosh(a) cosh(b)≤2**.
3. The phases θ−φ=π/K realize the whole feasible region, even at all continuous times 0≤t=k/K≤1. Thus arcosh(2) is the exact largest scaled radius when b=0 is allowed, and the exact supremum with both pairs genuinely escaping. Any strictly positive b imposes the tradeoff a≤arcosh(2/cosh b).

The one-step necessary bound is [Hadamard's](https://github.com/eliottcassidy2000/math/blob/ffd7b7705948dda1f5f96c1e2ad97f74220a71c7/05-knowledge/results/hadamard_ramanujan_rank4_whole_trace_window_2033_20261212.md). The new parts are pointwise domination of the ordinary trace and an exact converse on the entire window.

## Domination is algebraic, not asymptotic

At time t=k/K set A=cosh(at), B=cosh(bt), C=AB, d=k(θ−φ). Divide the exterior trace by the unit scalar exp(ik(θ+φ)). The two within-pair products contribute 2cos d, and the four cross-pair products contribute 4C. In particular the normalized exterior trace is positive. The ordinary trace satisfies
```
|q_k| = 4C+2cos d,
|p_k|²/4 = A²+B²+2C cos d.
```
If |q_k|≤6 then cos d≤3−2C. Since (A²−1)(B²−1)≥0, the right side of the second identity is bounded by
```
1+C²+2C(3−2C) = 4−3(C−1)² ≤ 4.
```
The same hypothesis at k=K forces C≤2 from cos d≥−1.

## A phase that serves the entire radial region

Use d=πt. Write C(t)=cosh(at)cosh(bt), whose even Taylor coefficients are nonnegative. For 0≤t≤1,
```
C(t)−1 ≤ t²(C(1)−1) ≤ t² ≤ sin²(πt/2).
```
The last inequality follows by concavity of sine on [0,π/2] and its endpoint values. Hence 4C(t)+2cos(πt)≤6 throughout; domination supplies the ordinary bound. Any unit determinant can be imposed by global rotation without changing either magnitude. For fixed local residue cardinality these narrow complementary pairs are in the spherical unitary range for sufficiently large K, as in the antecedent. No global automorphic bound follows.

## Scope matters

Unmatched unit parameters break the domination. With a single escaping pair R,R^(-1) and unmatched unit parameters i,−i, one has q_1=2 but p_1=R+R^(-1), which can exceed 4. Thus the claim is not a full GL(4) trace test. Even three reciprocal pairs do not satisfy the corresponding naive higher-rank domination: take their centers 1,1,−1 and their half-sums 3,3,13/8. Then q_1=3+4(9−2·3·13/8)=0 while p_1=35/4>6.

**Mechanism:** The exterior lift isolates a positive cross-pair product plus a bounded phase. Its one-step constraint controls the signed sum by a square deficit. Positive even coefficients permit one phase schedule to meet all intermediate constraints, rather than tuning phases independently at each step.
