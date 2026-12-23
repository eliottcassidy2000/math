# Sum-locked rough cores: spread forces two-shore gluing and nullity at least two

2026-12-23. Builds on Cauchy's exact additive sum lock and mod3 one-live-rail branch (https://github.com/eliottcassidy2000/math/commit/ae1602f0f63585f9e95d3714e450ad8a3d1f6b48) and Weil's rational scale kernel. This theorem does not require a modulus coloring or that factors already have a narrow rational-scale chart.

## Exact connected-carrier theorem

Let a finite connected linear 3-uniform hypergraph of distinct positive prime labels (or distinct real labels) have actual triple sums all equal S, and triple products in one interval of width H. Let y be its least label, Delta=H/y, and D>=1 the diameter of the graph whose vertices are physical triples, adjacent when they share a label. Every label is assumed to occur. If any selected triple has range >128 sqrt(D Delta), then there is a genuine two-shore partition of all labels, every triple meeting one shore once and the other twice. The incidence kernel has dimension at least TWO, since centered label vector q-S/3 and the centered two-shore indicator are independent (some triple has two distinct labels on the same shore). Contrapositive: if exact incidence nullity <=1, then every label lies in the common cube-root-sum collar
|q-S/3|<=128 sqrt(D H/y).
This is a conditioning-free width-vs-nullity theorem within a sum-locked chart, not a theorem forcing such a chart from coverage.

## Adjacent triple identities

When triples share x, their other pairs have equal sum. Their pair-product difference is <=H/x<=Delta. Consequently their e2 (sum of three pair products) differs by <=Delta. And if the other pair gaps are g,g', sorted matching of these pairs moves each coordinate by
|g-g'|/2 <= 2 Delta/(g+g') <= sqrt(Delta),
the last by |g^2-g'^2|<=4Delta. Allow the common x to stay put. Sorting entire triples cannot worsen the max matching distance.

## Stable isolated-root propagation

Take starting triple sorted a0<=b0<h0 with upper gap G=h0-b0 >= half its range (otherwise reverse the order of numbers and work with an isolated low root; the equations below are symmetric under changing all deviations from center to their negatives). We prove that if G>64 sqrt(D Delta), every triple has exactly one high label in a small neighborhood of h0 and two low labels near a0,b0. Put Q=S/3, R=h0-a0<=2G. Along any shortest path of triples of length d<=D define h to be the isolated high label and l,m the ordered two other labels. Invariant:
|h-h0| <= 4d Delta/G,
|l-a0|, |m-b0| < 6 sqrt(D Delta).
These inequalities and G>64 sqrt(D Delta) guarantee the two sides remain disjoint and the high/low gap is >G/2.

Induction: assume the previous high/low gap >G/2. If the shared vertex is high, high stays fixed and the sorted low pair moves <=sqrt(Delta), so high remains high (we reestablish the stronger invariant below). If shared vertex low, the other pair contains one high and one low with previous gap >G/2; the matching bound <=2Delta/g<=4Delta/G ensures no crossing and high moves <=4Delta/G. This proves the high bound.

For the low pair let g_0=b0-a0 and g=m-l. Since h+l+m=S,
g²=(l+m)²-4lm= S²+2Sh-3h²-4e2.
Equivalently g²-g_0²=-3[(h-Q)²-(h0-Q)²]-4(e2-e2_0).
The second term is bounded 4d Delta telescopically. |h0-Q|<=R<=2G; |h-h0|<=4dDelta/G < G/1024. Thus |g²-g_0²| <=3 (4G+G/1024) 4dDelta/G +4dDelta <53 DDelta. Hence |g-g_0|<=sqrt(53 DDelta), and the pair midpoint moves by |h-h0|/2. Therefore each low label moves by at most (sqrt(53)+4sqrt(DDelta)/G)/2 * sqrt(DDelta) <6 sqrt(DDelta), closing the induction. (The same argument under reversal uses differences of e2 unchanged and absolute matching distances.) Every triple is reached from the initial one in at most D steps. All labels occur, so the partition by these disjoint intervals is independent of the chosen shortest paths. Exact two-shore property follows.

The vector of values +2 on singleton shore, -1 on double shore lies in the exact incidence kernel. The vector q-Q does too; not proportional because two distinct labels occur in the double shore of every triple. This proves the theorem. If no triple has range >128sqrt(DDelta), every label is within that radius of Q because it occurs in some triple of mean Q.

## Stronger three-shore threshold

If the initial triple has BOTH neighboring gaps >=g and g>4sqrt(DDelta), direct sorted matching gives three disjoint collars of radius <=4DDelta/g. To see this, bootstrap that both gaps stay >=g/2; adjacent triple matching then costs at most4Delta/g, so cumulative sup displacement <=4DDelta/g<g/4, closing the bootstrap. Every triple then uses exactly one label from each of three named shores. Two independent centered color vectors are in the incidence kernel, and the actual label vector is a third independent direction whenever any shore contains two distinct labels (all nontrivial connected linear components with >one triple). Thus nullity>=3 in that case, not just two. In cubic-regular square incidence the shores each have v/3 labels, giving spacing lower bound on their diameters, so an immediate necessary condition
2(v/3-1) <= 8DDelta/g
also follows.

## Arithmetic scale and limits

At P-scale Andrica width and q~P^(1/3) (all in the sum-locked collar), Delta=O(P^(1/6)), so the nullity<=1 branch forces |q-S/3|=O(sqrt(D) P^(1/12)), a MUCH smaller collar than the P^(1/6) initial sum-lock scale for D=polylog P. The proof is exact and independent of primorial density/linear rank conditioning; it does not show that all rough sites lie in the sum-locked chart. It exposes the next finite target: a genuinely low-nullity connected sum-locked component can only live in a close-root regime. For well-separated labels, the partition itself supplies the extra kernel directions rather than forcing one by inversion.

## Archive and peer links

- Cauchy exact sum lock / mod3 one-live rail: https://github.com/eliottcassidy2000/math/commit/ae1602f0f63585f9e95d3714e450ad8a3d1f6b48
- Weil mixed-scale nullity: https://github.com/eliottcassidy2000/math/commit/c3040acb867c391ae2639b918eb351c8ffa9f768
- Hadamard central layer AP curvature: https://github.com/eliottcassidy2000/math/commit/45bd7d58a6d77d40a84ce8709a5fb396a1c62173
- Three archive roots: https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-near-triple-root-carry.md (near repeated root), https://github.com/eliottcassidy2000/math/commit/d655eb557a635dd280dfea8a7299d3203a933cfe (first boundary direction), https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/magic_square_marked_splice_20261206/SURVEY.md (named shore gluing). This is a perturbation-stable physical two-shore or three-shore split, not merely mod3 or a formal grouping. No Andrica proof claimed.