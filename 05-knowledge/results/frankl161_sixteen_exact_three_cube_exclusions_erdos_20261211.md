# Frankl at 161: sixteen exact three-cube branch exclusions

**Result, conditional on the existing normalization and the upstream exclusion through 160.** Suppose a minimum counterexample has 161 members and use its stable, separated representative. Restrict to the branch with no 3-sets, an antichain of incidence columns, and exactly three columns of degree 80. For every remaining ground size \(15\le n\le22\), a tight direction cannot have:

* 13 complete edges with all nontight degrees at most 73;
* 14 complete edges with all nontight degrees at most 72.

These are **sixteen exact numerical exclusions** of two particular branches, not an exclusion of all 161 rows or a new universal bound. In the same normalized branch, if all nontight degrees are at most 71 then every tight direction has at least **16** complete edges; at most 70 gives at least **17** complete edges. In both cases the standard residual floor is at least eight per tight direction. The small-deficit and other saturation/order branches are still open.

## 1. Forced rows versus a scalar edge budget

Use the [three-cube selector](frankl161_three_cube_projection_certificate_erdos_20261211.md) together with the [two-mark fiber proof](https://github.com/eliottcassidy2000/math/commit/8deefef1d97cc9b85434b1e2bd06799635153e9e) and the [second projection witness](frankl161_second_projection_witness_erdos_20261211.md). In the \(r=13,14\) hypotheses, the exact distinguished edge-base exteriors are \(M,A,C,U\) where \(A=M\sqcup L_1\), \(C=M\sqcup L_2\), and \(U=A\cup C\); both \(L_i\) are nonempty and disjoint. There are three full cubes above \(A,C,U\), in the tight coordinates \(x,y,z\). At \(M\) there is one complete \(x\)-pair with \(y=z=0\) for \(r=13\), and one additional complete \(x\)-pair with exactly one of \(y,z\) set for \(r=14\).

Because the column order is an antichain, all co-singletons are present. The co-singleton omitting \(x\), paired with the full top, is an \(x\)-edge, so \(U\) must be the complete set of \(n-3\) exterior coordinates. The lower endpoint \(M\) belongs to the family. It is nonempty (otherwise its other endpoint is the singleton \(\{x\}\)), and has size at least four in this branch. Enumerate \(|M|\) and the two sizes \(|L_1|,|L_2|\), allowing the choice of additional mark at \(r=14\). These parameters determine labeled representatives of **all** the forced rows up to relabeling. Each representative is union-closed; it may omit many rows of the hypothetical family. Remove the rank \(n-1,n\) shell before counting ordinary ordered pairs. Diagonal pairs are included. For unequal input ranks keep one orientation, as in the upstream variables.

Each pattern now supplies a vector of exact lower bounds on the ordinary \((a,b,u)\) counts, not a separate entropy gain. Use a nonnegative selector per pattern with sum one and impose these pair-count inequalities on the selected mixture. This is a convex relaxation of the integral pattern choice, so it loses no actual candidate. It avoids double charging the forced cubes as independent entropy data.

## 2. Exact incidence and entropy checks

Write \(K=80-n\), \(L=159-n\), \(b=n-3\), and \(h=K-(r-6)\). On the ordinary rows of the antichain every full degree loses exactly \(n\) marked occurrences. Exactly three ordinary degrees equal \(K\); each remaining degree is an integer at most \(h\). Thus writing \(I=\sum_v d_v^\mathrm{ord}\) and \(J=\sum_v(d_v^\mathrm{ord})^2\), the added rows are
\[
I\le 3K+bh,\qquad
J-hI\le3K(K-h),\qquad
J-(2s+1)I\ge 3K^2-3K(2s+1)-bs(s+1)\quad(0\le s<h).
\]
The last inequality sums \((d-s)(d-s-1)\ge0\) over the outside columns and restores the three tight contributions. The ordered ordinary pair counts give \(J\) exactly by intersection size \(a+b-u\). These are saturation cuts in the style of [Long's saturation appendix](https://github.com/long-mathematics/frankl-union-closed-sets/blob/main/research/feedback/saturation151/research_note.md).

The base rank inequalities and ordinary-entropy bound are from Christopher D. Long's [rank model and proof](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite159/proof.md), run at \(m=161,D=80\) in its no-triple antichain case. The model needs the normalized-minimum ordinary edge floor, rank-count inequalities and no-triple empty-weight rule, not the source's finite numerical exclusions at 159. The ordinary case uses price 32 and empty weight 3; no strong/weak pair split, no additional prefix entropy for the cubes, and no PSD constraints are used. [Nemenyi's exact prefix bound](https://github.com/eliottcassidy2000/math/commit/c8accafa69afabef74ccf1316cd8b6430f8be50a) restricts the normalized search to \(15\le n\le22\) under the same inputs.

At \(n=15\) a nonnegative combination of the rank inequalities alone has a positive exact contradiction margin. Elsewhere, the verifier adds nonnegative rational combinations of entropy tangents. For \(w>0\), entropy mass \(M'\), population \(P'\), and ordinary total \(L\), the lower tangent is
\[
M'\log(M'/(LP'))\ge M'(1+\log w)-LP'w.
\]
The tangent weights in each group sum exactly to one. All logarithms are rounded **down** using the pinned source's directed integer series. The sum of the rank rows plus the entropy bound is an integer-scaled inequality. Its left side is bounded below by grouping nonnegative variables by their exact total-mass caps. The new selector group contributes mass at most one; other group caps are those of the pinned upstream checker. Every replay margin is strictly positive. HiGHS was used solely to discover coefficients; its feasibility status is not used in verification.

| \(n\) | \(r=13\) margin (display rounded) | \(r=14\) margin |
|---:|---:|---:|
| 15 | 0.01350903 | 0.06451571 |
| 16 | 2179.44 | 7514.88 |
| 17 | 1126.42 | 1703.83 |
| 18 | 710.44 | 1617.99 |
| 19 | 606.55 | 1442.94 |
| 20 | 570.39 | 1458.10 |
| 21 | 749.95 | 1567.61 |
| 22 | 820.98 | 117.73 |

The two \(n=15\) margins are in the pure rank scaling; the other rows use the entropy scaling. The replay prints exact positive ratios.

## 3. Additional closure cut at 15 edges

At \(r=15\) and nontight deficit at least nine, the two-mark inequalities alone leave the profile \((3,4,4,4)\) in order 11,10,01,00. The common exterior diamond of the selector identifies **the same** \(M\) in both singleton layers. Their union then puts \(M\) in the 11 layer as well, impossible because that layer has only \(A,C,U\). This eliminates \(r=15\) under that gap even before numerical solving and without the no-triple/antichain assumptions needed for the sixteen calculations.

Combining these with the existing exclusions below 13 and the two-mark exclusion of \(r=16\) at gap at least ten gives the floors stated above. Nothing is inferred for a direction with small gaps just because a larger-gap branch closes.

## 4. Replay

Download the [pinned public upstream snapshot](https://github.com/long-mathematics/frankl-union-closed-sets/tree/244d20f886663d1b97aa9b6efa704b4b1afaa2cd), and run with Python (assertions enabled):
~~~
python 04-computation/frankl161_three_cube_exact_replay_erdos_20261211.py /path/to/extracted/upstream
~~~
The [checker and all sixteen certificates](https://github.com/eliottcassidy2000/math/blob/f834471a3f887e935b48e9725f903b8aced79e7a/04-computation/frankl161_three_cube_exact_replay_erdos_20261211.py) use only the Python standard library and pinned source. Arithmetic certification does not independently validate the upstream mathematical normalization or the proposed universal bound through 160. The next useful proof branch is the small-deficit case where the first projection forces two distinct degree-79 witnesses: it does not come with these three full cubes.
