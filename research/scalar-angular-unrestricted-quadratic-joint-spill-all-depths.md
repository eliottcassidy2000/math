# The unrestricted joint spill for a quadratic is exact at every depth

Extend the [depth-four cascade](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a7b0d8bba1337f7e64964cfb49942b0a3b0c4eb7/sources/scalar-angular-unrestricted-first-two-spill-layers-gap.md) and the [all-prime depth-three theorem](https://github.com/eliottcassidy2000/math/blob/8b063838f791a30db295673df1560dc5c1b32e06/research/ramanujan_angular_depth_three_joint_spill_no_gain_criterion.md). Let p≥5, j=2, b≥2, and prescribe any nonzero quadratic binary first-layer word f in the balanced rank-two terminal transpose model. Let ρ be its rank (1 or 2), and require zero leading digits on all other layers. With **all** reciprocal input layers available, the exact combined support on layers 2 through b, modulo p^b, is
```
ρ·[(b−2)(p−1)+(p−2)].
```
In particular p=5, f=XY gives 30 at depth five, attained by (8,8,8,6). The upper bound is the previously constructed [one-branch-per-root lift](https://github.com/eliottcassidy2000/math/blob/bfc394b0908f6a07d8f43db9954cb4ad997df29f/research/ramanujan_angular_terminal_top_only_joint_spill_optimum.md), and the point here is that lower reciprocal inputs cannot do better.

## Prefix reduction

Use c=p−2. A depth-d output from reciprocal component w_e is p^(t−1)F_t with t=d+e−b>0, pushed forward on the input and pulled back on the output; other blocks vanish. Here F_t acts on depth-t ports. The first H output layers of any ambient-b word give a case of the ambient-H problem: push w_e to level e−b+H if that level is positive, and discard the rest. For d≤H the block uses t≤e−b+H and the same factor p^(t−1), so these are literally the same prefix reads. Reducing modulo p^H can only decrease support. Thus the inductive optimum at H is a valid lower bound for the first H layers in every larger chart.

The known H=2,3 results start induction. Write s_d for the support at layer d. Suppose b≥4 and the total is strictly below the displayed formula. The prefix bound at b−1 forces s_b<cρ+ρ. The top reciprocal input w_b has at least ρ active roots, and each has an active descendant at depth b−1. Each active parent charges at least c output children, since a nonzero quadratic leading coefficient allows at most two roots. Since ρ≤2<c, there are exactly ρ active parents at level b−1, one per active root. At every intervening level the active ancestors therefore form one branch from each of these roots: nonzero totals always have a nonzero child, so no further active lower port can occur.

The lower contributions at layer b are constant on each b−1 sibling block, and the top one is divisible by p^(b−1). A lower constant nonzero mod p^(b−1) fills all p places in the block. Even if active, this adds at least two marks to the per-parent lower bound. But s_b<cρ+ρ≤cρ+2, so the entire lower contribution vanishes mod p^(b−1). Divide by p^(b−2) and vary the depth-(b−1) port within its parent. The contributions from w_e with e≤b−2 are constant there, while the contribution from w_(b−1) varies as a quadratic with leading coefficient given by its depth-(b−2) input totals, up to a unit. Since the sum vanishes, these totals are divisible by p.

## Backward cascade

We now force s_d≥(p−1)ρ for d=b−1 down to 3. Assume this on all the later nonterminal layers. Subtract those bounds, s_b≥cρ, and the inductive prefix bound through d−1 from the proposed total. This gives s_d<cρ+2ρ≤cρ+4.

The w_(b−1) term at layer d has weight p^(d−2) and uses input totals at depth d−1. Those totals are divisible by p: at d−1≤b−2 this follows by pushing forward the already divisible depth-(b−2) totals. So this contribution and the top-input contribution are divisible by p^(d−1). The sum from all earlier reciprocal layers is constant on blocks coming from depth d−2, each containing p² layer-d marks. If it were nonzero mod p^(d−1) on such a block, all p² marks would change, contradicting s_d<cρ+4≤2p. We may therefore divide the lower contributions by p^(d−1).

Modulo p after this division, their value on each child direction of a depth-(d−2) output parent is a polynomial of degree at most two: w_(b−1) contributes F_(d−1) of its divided totals, all earlier terms are constant there. Any inactive depth-(d−1) port where this polynomial is nonzero fills p marks, in addition to the cρ marks in active blocks. That is impossible because 2ρ≤4<p. There is at most one active direction under each parent, so at least p−1 child directions are zeros. Thus every lower polynomial vanishes identically. The normalized read on every active block is now a single translated square, since the branch has a unique active child in w_b pushed to depth d. It occupies p−1 marks, proving the backward bound.

At the first backward step d=b−1, vanishing of the leading coefficients also shows the depth-(b−3) totals of w_(b−1) are divisible by p²: those are the parent totals of the once-divided vector. In particular its root totals are divisible by p². At d=2 this is exactly the only lower reciprocal term, so the normalized read is again a translated square on each active block. Hence s₂≥(p−1)ρ. Summing these bounds and s_b≥cρ yields the claimed optimum, a contradiction.

The proof uses the measured mod-p leading coefficients with the coherent projective sections in the cited block formula. The idle p²-block test is where the arithmetic lift, rather than just the leading code, enters. This is a scalar reconstruction result, not a transfer to the Lean projective object.

## General no-gain criterion; exact for one weighted power

In fact the same argument uses only the inequalities below. Put c=p−j, let ρ be the shortest weighted-power decomposition length, and put E=(j−1)ρ. For j≥2, if
```
ρ < c+1,     E ≤ min(c,j),     2E ≤ p,     cρ+2E ≤ p²,
```
the exact unrestricted formula is ρ[(b−2)(p−1)+c]. The two-layer base follows from the cited first-two-spill bound, whose extra term is now E. Under a strict improvement at depth b, s_b<cρ+E: this forces exactly ρ active top parents since E≤c and excludes a block filled by a lower valuation constant since E≤j. In the backward step the prefix estimate becomes s_d<cρ+2E. This excludes an entirely full p² block at lower precision and even one inactive full p block on top of the cρ marks. The polynomial has degree j≤p−2, so the p−1 empty child directions still force zero. The backward proof is otherwise unchanged.

In particular for **one weighted j-th power** (ρ=1), every 2≤j≤(p+1)/2 satisfies all four inequalities. This is an all-depth unrestricted optimum for higher weights, not just for quadratics. At p=7, weight 4, and depth five, one power has exact total 21, attained by (6,6,6,3). Weight one has the same formula directly from the individual-layer lower and upper bounds, because c=p−1.
