# Moore-57 image gap: no weights from 59 through 69

For a hypothetical degree-57 Moore graph, the mod-five Laplacian image has no non-column word of weight less than **70**. A weight-70 word, if it exists, is constant on its support. This continues the [off-column bound through weight 64](https://github.com/eliottcassidy2000/math/commit/23f238f54728d222260cdf864b2bb8a54a2162cb) and [Nemenyi's separate exclusion of weight 65](https://github.com/eliottcassidy2000/math/blob/595a72770c1573551b414c491fc424deda70d205/05-knowledge/results/moore57_mod5_kernel_weight_90_equality_20261210.md). The new shells are 66–69.

## A few extra covers cannot hide a wrong coefficient

Assume w is between 66 and 70. A nonzero image word z of this weight has nonzero constant Lz, since the [kernel distance is at least 90](https://github.com/eliottcassidy2000/math/commit/13e09cf295f16c7681c9135b80fbe7a204dcdc8b); normalize Lz=1. Let k be the maximum closed-neighborhood overlap with the support S and root the graph at a vertex v attaining it. As in the earlier gap note,

    w(w−1) ≤ k(58w−3250),   k≤w−56.

Write T=S\N[v] and e=w−k−56, so |T|=56+e. A root branch consists of its parent in N(v) and its 56 leaves. Every point of T covers exactly one leaf of each branch by its own closed neighborhood: in its own branch it covers itself, and in another branch the unique two-path to that parent supplies the leaf. Let b=57−k, a lower bound on the number of blank branches (branches whose parent is not in S). At a leaf of a blank branch, Lz=1 forces at least one cover from T, so each such branch has precisely e excess covers.

Let B count the points of T whose coefficient is not −1; call those points bad. We need three inequalities if B>0:

1. A bad point in a blank branch other than its own must be part of a collision: if it is the unique cover, the leaf is outside the support and its equation forces the point's coefficient to be −1. In any blank branch at most 2e cover incidences are in collisions. Therefore B(b−1)≤2eb.
2. In every blank branch containing no bad point of its own, all B bad points are in collision groups; there are at most e such groups, so at least max(B−e,0) pairs of bad covers coincide. At least b−B branches qualify. Two distinct bad vertices have one common closed-neighborhood point, or two when adjacent. There are at most B(k−1)/2 adjacent bad pairs. Thus 2(b−B)max(B−e,0)≤B(B−1)+B(k−1).
3. Fix a bad point. Exclude its own branch, at most 2(B−1) branches where it can coincide with another bad point, and at most k−1 where its covered leaf is another support vertex (an adjacent one). In every remaining blank branch its leaf is outside the support. That leaf needs at least two additional good covers, because with one good cover of value −1 the leaf equation would force the bad cover to have value zero. Good partners obtained at distinct such leaves are distinct, by the absence of four-cycles. Therefore 2(b−2B−k+2)≤w−k−B.

These three integer inequalities exclude every B>0 in the stated range. Here is a short exact replay, using the lower bound b throughout:

~~~js
for(let w=66;w<=70;w++) for(let k=1;k<=w-56;k++){
  if(k*(58*w-3250)<w*(w-1))continue;
  let e=w-k-56,b=57-k;
  for(let B=1;B<=w-k;B++)
    if(B*(b-1)<=2*e*b &&
       2*(b-B)*Math.max(B-e,0)<=B*(B-1)+B*(k-1) &&
       2*(b-2*B-k+2)<=w-k-B)throw Error("unexcluded coefficient pattern");
}
~~~

Thus all coefficients on T are −1.

## The parents are also forced

On a blank branch a leaf outside T has cover count 1 mod 5, and a leaf in T has count 4 mod 5 (its own cover counts as one). Each count is positive. Consequently e has the form 5a+3c with a,c≥0, and c is the number of leaves in T in that branch. Since e≤8, the possible e are 0,3,5,6,8. If e is not divisible by 5, each blank branch contains at least one vertex of T.

Now consider an occupied parent of coefficient h different from −1, so h=1,2 or 3. In its branch let t₀ be the number of points of T. A leaf outside T has cover count congruent to 1+h mod 5, while a leaf in T has cover count congruent to 4+h mod 5. Thus the minimum total covers on that branch for h=1,2,3 respectively are

    2(56−t₀)+5t₀,    3(56−t₀)+t₀,    4(56−t₀)+2t₀.

Since |T|≤64, only h=2 could work, and it needs t₀≥(168−|T|)/2≥52.

If e is not divisible by 5, the blank branches already contain at least b points of T, contradicting this concentration in one occupied branch. If e=0, the concentration must contain all 56 points of T. Any other occupied branch is then covered bijectively (no leaf can have two neighbors in the one populated branch). Its leaf equations force its parent to be zero, impossible; there are at least two occupied parents by the lower bound on k.

If e=5, each blank branch has exactly one six-cover leaf and no leaf in T. The large occupied branch contains at least 54 of the 61 points of T. A six-cover leaf in a blank branch can take at most one neighbor from that large branch, since any two of its leaves already have their parent as common neighbor. Hence each blank branch spends at least ten distinct pairs among the at most seven T points outside the large branch. Those pairs cannot be re-used at any second leaf. This is impossible even with three blank branches. It follows that all occupied parents have coefficient −1.

## Exclude the four shells

If the root is outside S, all coefficients are −1 and the image check Σz=0 forces 5|w. If it is inside S, that sum gives z_v=w−1 mod 5, and its own equation gives k≡4−2w mod 5. For w=66, no permitted k satisfies the congruence. For w=67,68,69, the only possibilities are k=10,8,11 respectively, yielding e=1,4,2, none of the allowed cover excesses. This rules them all out. At w=70 the same reasoning gives z_v=−1 if present, proving constancy at the first surviving weight.

These are necessary conditions on a hypothetical graph, not an existence claim for the weight-70 word.
