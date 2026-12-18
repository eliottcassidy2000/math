# Generalized Hasse weights on an arbitrary marked union of circles

[Circle peeling](https://github.com/eliottcassidy2000/math/blob/900e422da074da9d890687d35277c89691a20a0f/research/witt-two-block-circle-peeling-exact-named-rank.md) gives a rank on one circle at a time; [the full-graph staircase](https://github.com/eliottcassidy2000/math/blob/1feb47fcfcc23c86ece6f0025f19e1b47d247928/research/witt-two-periodic-hasse-blocks-full-weight-hierarchy-separated-range.md) gives support on an entire field graph. There is an exact interpolation: puncture the two-block code to any t distinct full affine subfield circles, disjoint or intersecting.

Let K=F_(Q²), 1≤t≤s, and evaluate bidegree at most (s−1,s−1) on a fixed union S of t such circles, each with Q+1 affine Frobenius-graph sites. Assume Q+1>2(s−1). The punctured code has dimension s²−(s−t)². For subcode dimension h between one and that dimension, let
```
m₀ = min {m≥1 : (s−t+m)²−(s−t)² ≥ h};
a = s−t+m₀;
j = a²−(s−t)²−h;
B(m) = min |S \ U|, over unions U of t−m circles from the fixed family.
```
If
```
Q+1 > max_(m₀<m≤t) [2m(s−1)+m(m−1)]/(m−m₀)
```
(empty max zero), the exact h-th generalized weight on this union is **B(m₀)−j**. In particular for disjoint circles it is m₀(Q+1)−j. In the intersecting case the only additional geometry in the answer is the number of sites left uncovered by selected guaranteed-zero circles. This is a punctured local code, not an integral comparison.

Each circle is a smooth bidegree-(1,1) curve; using its projective parameter, a bidegree-(a−1,a−1) polynomial restricts to a degree-(2a−2) section. Thus vanish on a whole circle iff its equation divides the polynomial, since Q+1 exceeds every such degree. Circle equations are distinct irreducibles. The full kernel is their product times bidegree ≤(s−t−1,s−t−1), of dimension (s−t)², with degree bound −1 meaning zero.

For a subcode let U be exactly the union of the killed circles, with m circles not killed. Dividing by their product leaves bidegree ≤(s−t+m−1,s−t+m−1) and dimension capacity (s−t+m)²−(s−t)² after modding out by the original kernel. Hence m≥m₀. If m=m₀, there can be at most j additional common zeros off U: any ≤2a−1 named sites have independent evaluations in the residual polynomial space, by allocating all but one between X-linear and Y-linear factors. These evaluations descend through the remaining circle kernel. Since j≤2a−2 by minimality of m₀, having j+1 outside zeros would impose too many independent conditions. Conversely choose the killed subfamily attaining B(m₀) and impose any j other named zeros; the dimension of their solution space is exactly h. No extra killed circle can appear by the dimension bound, and no extra outside zero by the independence bound.

If m>m₀, each of the m unkilled circles has at least Q+1−2(s−t+m−1) live sites before subtracting its intersections with killed circles. Any two distinct circle equations meet at most twice by Bézout. Taking the union loses at most 2m(t−m)+2 binom(m,2) further sites (an overcount of possible losses is fine). Hence the live support is at least m(Q+1)−2m(s−1)−m(m−1). The separation condition makes this larger than m₀(Q+1)≥B(m₀)−j. This rules out larger active families and proves the formula.

For two full disjoint circles over F_81 with s=3, the dimension is 8 and the support staircase is 8,9,10,16,17,18,19,20. If the two circles meet at i sites, i=0,1,2, the staircase is reduced by i at every rank; the coarse bound asks Q+1>10, and Q+1>8 suffices for t=2 using the exact intersection i≤2 in the comparison (at m=2, at least 2(Q+1−4)−i live sites vs. Q+1−i). Thus F_81 does give the stated example, since 2(10−4)>10.
