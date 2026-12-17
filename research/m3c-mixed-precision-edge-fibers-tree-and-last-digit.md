# Mixed-precision M3c edge reads: exact fibers and transition images

The [single-precision repair law](https://github.com/eliottcassidy2000/math/blob/b0cee90a6294a05b1ba96c06f7fe95173453d969/research/m3c-modular-score-exact-edge-read-and-erasure-law.md) concerns the runner M3c score, not functional-digraph MC3. Here every labelled edge may be read at its own precision. We obtain the full remaining group by a weighted spanning tree and the sizes of its descendant subtrees. In particular, **no number of shallower reads can replace a missing full-precision read for uniqueness**, although they can reduce an ambiguity above its last layer. The same calculation gives the exact image across different precision levels, answering the distinction in [Shannon's pivot transition](https://github.com/eliottcassidy2000/math/blob/0580939a01f2208fd82d89d654c02a2c356bb839/research/frieze-gauge-precision-descent-finite-fibers-shrink.md) for a different group.

## Formula

On n vertices take a prime p with a=v_p(n)>0, and a working modulus p^e, e≥a. All named triangle curls and vertex divergences are known. The difference of any two compatible edge charts is the gradient of an anchored potential t, with n t_i=0 and sum t_i=0. Thus t=p^(e−a)y, y in (Z/p^a)^n with y_o=0 and sum y_i=0, as in [the modular score split](https://github.com/eliottcassidy2000/math/blob/6db8fc4fa0ed9e3cb36adf1712f0da315bca4b32/research/m3c-integral-score-circulation-critical-group-and-modular-blindness.md). After subtracting any one solution, a normalized read on ij has kernel y_i−y_j=0 mod p^l_ij, 0≤l_ij≤a. Equivalently it is an original-edge read at precision p^(e−a+l_ij). Missing edges have l=0.

Choose a maximum-weight spanning tree using weights l. Root it at o, write s_f for the number of descendants below its oriented edge f (including the child). Put
```
b = min(a, min_f [l_f+v_p(s_f)]).
log_p |K| = sum_f(a−l_f) − (a−b).
```
Indeed the tree path for any non-tree edge has every weight at least that edge's weight, otherwise one exchange improves the tree. The normalized kernel can therefore be described by independent increments d_f in p^l_f Z/p^a and the one linear condition sum_f s_f d_f=0, since each increment contributes at every descendant. The image of the sum is the ideal p^b, proving the formula, including when some terms are zero modulo p^a.

For z between 0 and a, replace each l_f in the formula by max(l_f,a−z) to obtain log_p |K[p^z]|. The successive differences of these logs count the cyclic factors of order at least p^z, so this is an exact invariant-factor algorithm. No new maximum spanning tree is needed, since taking a max with the common threshold preserves the original bottleneck comparison.

Across levels e and e+s (still both at least a), use coherent fixed observations at those levels and the same normalized read depths. When there is a finer solution, its coarse reduction gives a distinguished point. Relative to it the image is precisely p^sK: the potential written p^(e+s−a)y at the fine level reduces to p^(e−a)(p^s y) at the coarse level. The image cardinality is |K|/|K[p^s]|. This keeps track of which coarse possibilities lift, unlike merely counting their fibers.

## Full-precision reads decide uniqueness

Every nonzero finite p-group has a nonzero element killed by p. In this model such an element has every y_i divisible by p^(a−1). Hence every edge of weight below a is blind to the last order-p layer. Unique reconstruction from the whole bank holds iff it holds from only its weight-a subgraph. The exact test is connectivity or two components with either size coprime to p. In particular the optimal one-full-edge-erasure budget is unchanged by allowing arbitrarily many below-full reads; they do not constrain the final surviving order-p potential after an erasure.

This extends to the entire distance governing wrong and erased edge symbols. Any nonzero difference can be multiplied by a power of p to get a nonzero order-p difference, without creating a newly disagreeing read. Thus the minimum distance of the mixed bank is exactly that of its full-depth subbank, and the [eligible-cut formula](https://github.com/eliottcassidy2000/math/blob/e74b194d7a0d45b3cce4ead0c8c89a4d5d2b7609/research/m3c-modular-blind-spot-exact-edge-repair-cuts.md) applies there. Shallow reads can still matter for distances between particular higher-order pairs.

Example: n=4, p=2, a=2, root 0. Measure every edge at normalized depth one except 01, which is measured at depth two. A rooted star with weights (2,1,1) gives b=1, hence |K|=2. Directly the residual y=(0,0,2,2) is nonzero, invisible on every half-precision edge. Upgrading edge 02 to full depth resolves it. Upgrading 23 instead leaves two balanced components and fails despite the same total read budget.

## Archive transfers and limit

- The [residue-tree precision card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) suggested tracking digits by the merge tree. Here a maximum spanning tree preserves each threshold partition before a single marked size constraint is applied.
- The [Pell signed-versus-square clock](https://github.com/eliottcassidy2000/math/blob/8cbe801a47a75d4252a65e59696523b2e9b30c7c/research/collatz-pell-square-clock-prime-powers-and-delayed-lifts.md) separates the finite observable from liftability, prompting us to count a transition image and not just the groups at two levels.
- The [Gilbreath extreme-fold ledger](https://github.com/eliottcassidy2000/math/blob/0baba769757cec940c861d932f0c8b1ac1954012/research/gilbreath-exact-extreme-folds-linear-residue-piece-budget.md) retains holes missed by taking an interval hull. The exact analogue here is the descendant-size ideal: measuring the number of components without their sizes can misread the last layer even with identical depth budgets. This does not constrain an actual consecutive-prime front or realize an equal-area rectangle seam.

Checked 1480 subgroup counts by exhaustive potential enumeration over 610 deterministic mixed-depth banks, also comparing the full and mixed minimum distance on each bank. Parameters (n,p,a): (4,2,2), (3,3,1), (6,3,1), (6,2,1).
