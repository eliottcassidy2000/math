# Pollock: the two-residue collision has only the additive integral chart

In the degree-27 opposite-composition setup of [Gauss's good-reduction obstruction](./gauss_pollock_degree27_good_reduction_two_denominator_digits_excluded_20261211.md), suppose the monic inner and outer factors are integral, all parameter roots are in an unramified extension at 3, and the outer cubic has **exactly two distinct reductions**. Assume additionally that \(\bar u=v^3\) for a monic cubic \(v\), and that both reads have denominator depth at most two. This is a partial result for colliding outer reductions: it excludes the possibility that the **\(1+2\) label read is integral**. If the irreducible label read is integral, its possible reduction charts have an exact additive normal form (below). Neither the noncube branch nor all collisions are ruled out.

## What survives collision

Work on each true outer fiber separately. Its nine roots reduce in clusters whose sizes are multiples of three because \(\bar u=v^3\). The six-cluster exclusion in [Gauss, §1](./gauss_pollock_degree27_good_reduction_two_denominator_digits_excluded_20261211.md) uses only that fiber's label bijection, its two chart fields, and unramified Taylor expansion; not the distinctness of outer reductions. Thus each true outer fiber has three clusters of size three, and \(v\) is simple on the two relevant outer levels. These two levels, after cube-root Frobenius, lie in \(\mathbb F_3\); a repeated and a simple root of a cubic with precisely two distinct roots are both rational.

An integral read \(k\) is constant on each of the six distinct residue clusters. Its reductions distinguish the three actual labels, so all three lifts in any representative true fiber have the same exact value of \(k\). Consequently \(\bar k-k_{\rm label}\) vanishes to order at least three at the residue. In characteristic three this implies \(\bar k'\) vanishes to order at least three there; the derivative has degree at most 12 but at least 18 zeros counted with multiplicity. Hence \(\bar k=h^3,\ \deg h\le4\). On each simple \(v\)-fiber, \(h\) maps the three residues bijectively to the three label roots, commuting with Frobenius (up to the harmless cube-root permutation).

## Two distinct outer residues force additive \(v\)

In the \(1+2\) chart, each level would require exactly one rational root of \(v(t)-U\). If \(v\) is additive up to translation, a simple level has either 0 or 3 rational roots. If it is not additive, translating and scaling input and output over \(\mathbb F_3\) puts it in the form \(t^3+t^2\); that form has exactly one rational value (2) with exactly one rational preimage. Either way the two distinct levels are impossible.

In the irreducible chart, each level requires zero rational roots. The nonadditive normal form misses only one rational value, so \(v\) is additive. The only additive simple monic cubic that misses two rational values is \(v=t^3-t\), up to output translation, and the two levels are \(U=\pm1\).

## All nine integral reduction charts in that frame

Put \(U=t^3-t\). A degree-at-most-four \(h\), on the fiber \(U\), becomes \(c(U)+a(U)t+b t^2\), with \(a,c\) affine. The fiber has \(\operatorname{tr}t=0\) and \(\operatorname{tr}t^2=2\). Label trace 1 forces \(b=-1\). On either level \(U=\pm1\), \(1-t^2\) has characteristic polynomial \(X^3-X^2-2\). Indeed the elementary symmetric coefficients of the three \(t\)-roots are \(0,-1,U\). For their squares they are \(2,1,U^2\); shifting and negating gives trace 1, middle coefficient 0 and product 2. Translating \(t\) by a rational element preserves the fiber, so for each prescribed linear coefficient \(a\) there is exactly one constant \(c=1-a^2\) with the required characteristic polynomial. Uniqueness also follows because two distinct constants add a nonzero rational translation to a label set, and such a three-point orbit would have trace zero.

Thus all solutions are
\[
 a(U)=a_0+a_1U,\qquad
 c(U)=1-a_0^2-a_1^2-2a_0a_1 U,\qquad h=c(U)+a(U)t-t^2
\]
with \(a_0,a_1\in\mathbb F_3\). This classifies nine reduced readers, not nine lifts over \(\mathbb Q_3\). In particular it leaves a very small explicitly parameterized target for the next digit.
