# Missing complementary states cost nothing from eight balanced ports onward

Work at the even-port sharp singleton horizon: among 2m ports with zero singleton reads, each state assigns a half-turn to exactly m ports. A cut A reads E[(-1)^|A∩B|] for a random m-set B. For **every m≥4**, any prescribed state C *and its complement* can both be forbidden while attaining the globally optimal worst proper-cut leakage **1/(2m−1)**. In particular the 1/4 cost of a hole in the [six-port reoptimized clock](https://github.com/eliottcassidy2000/math/blob/d56c6becf666c23171939e12cb62150fe2e23311/research/six-port-clock-one-hole-sharp-reoptimized-budget.md) does not persist at eight or more ports.

The lower bound is universal: writing s_i=(-1)^[i∈B], the exact balance Σ s_i=0 forces the average pair read to be −1/(2m−1) by squaring. We construct a law in which every pair is optimal and every larger proper cut stays below the same cap.

## A three-layer switch for m≥5

Start with the uniform middle layer, mass w=1/binom(2m,m) per state. Let K=|B∩C|. Treat each overlap layer uniformly, with symmetry exchanging C and its complement. For i=0,1,2 the paired layers K=i or m−i have squared displacement (m/2−i)² from the center. Delete the total mass 2w on the outermost pair i=0. Add total mass A on i=1 and remove total mass B on i=2, where
```
A = 4w(m−2)/(m−3),    B = 2w(m−1)/(m−3).
```
The two equations A−B=2w and A(m/2−1)²−B(m/2−2)²=2w(m/2)² verify mass and second-moment preservation. The layer i=2 starts with 2 binom(m,2)²w, more than the removed mass. Complement symmetry kills all odd cuts including the singleton reads. The within-shore pair means depend only on E K and E K², hence remain exactly −1/(2m−1). Exchangeability inside each shore makes every cross-shore read equal; the zero sum of pair reads incident to any single port, including its diagonal 1, pins these to the same value.

For the original uniform layer let μ_j be any j-cut mean. The pointwise balanced sum gives the recurrence j μ_(j−1)+(2m−j) μ_(j+1)=0 for 1≤j<2m by multiplying by a j-cut sign. Thus all even cuts of size 4≤j≤m have magnitude at most 3/[(2m−1)(2m−3)], by the decreasing absolute ratios up to the middle. Complements reduce all larger cuts to this range or to singletons and pairs. The switch changes any mean by at most 2A. For m≥5,
```
2A ≤ [2m−6]/[(2m−1)(2m−3)].
```
For m=5 check 12/252≤4/63. For m≥6 the inequality follows from binom(2m,m)≥12m²≥4(m−2)(2m−1)(2m−3)/(m−3)², where the first bound holds at m=6 and propagates by the successive binomial ratio 2(2m+1)/(m+1). This supplies the full worst-cut bound with both holes.

## Eight-port endpoint

For m=4 the same estimate is too crude. Use relative weights 9 on every state with K=1 or 3, 6 on every state with K=2, and zero on K=0 or 4; the total is 504. Every pair read is −72/504. For four-cuts classified by i=|A∩C| up to shore exchange, the signed numerators are −72 for i=0, 72 for i=1 and 24 for i=2. Odd cuts vanish by complementation. These integer numerators are obtained by summing the hypergeometric counts in the two shores, and all 254 proper nonempty cuts were directly replayed. Thus the optimum is 1/7 with two prescribed complementary states absent.

The [six-port Petersen dual](https://github.com/eliottcassidy2000/abstract-structures/blob/9ac0099e058607de5a394af4c4f3296c70992539/abstract-concepts/six-port-petersen-dual-named-triple-clock.md) is a special small endpoint; [marked binary matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) suggests keeping the shore identity while changing the three overlap levels. Here the two preserved moments protect the actual pair reads; the budget for every higher cut follows from a separate total-variation bound. No claim is made on the greatest number of deletions or smallest optimal support.
