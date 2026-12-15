# Empty-block interpolation enlarges the unrestricted no-gain range at every depth

In the balanced rank-two terminal transpose chart, prescribe a nonzero first-layer binary form f of degree j and all other leading digits zero. Let ρ be its weighted-power rank over F_p. For 2≤j≤p−2 put
```
c=p−j,    δ=(j−1)ρ,    Q=cρ,    A=(p−1)ρ=Q+δ.
```
The exact unrestricted joint actual support in spill layers 2 through D, for every 2≤D≤b, is
```
(D−2)A+Q
```
under the conditions **δ≤c and 2δ≤p**. This extends the [previous all-depth criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8c53755ca2f53ef916f9840bb10fded9ae73e04a/sources/scalar-angular-unrestricted-first-two-spill-layers-gap.md), which required δ≤min(c,j). The new range includes rank-three cubic words at p≥13, rank-two cubics at p≥11, and rank-two quartics at p≥13. For example X²Y over F₁₃ costs 138 marks in layers 2,…,5, with profile (36,36,36,30). Its rank is three: a sum of two independent cubes is squarefree over the algebraic closure, whereas X²Y has a double root; the three-cube polarization identity gives an upper bound of three.

## Model and previous tools

In the normalized terminal transpose convention, reciprocal depth e contributes at output depth d only when t=d+e−b≥1; it contributes p^(t−1)F_t after pushforward of input marks and pullback on output marks. Here F_t is the unweighted depth-t angular convolution in coherent charts. Within a depth-t output sibling fiber its first residue is a degree ≤j polynomial; the degree-j coefficient is a unit times the reciprocal total at the matched parent. This is the [terminal block formula](https://github.com/eliottcassidy2000/math/blob/05e412fa50a468d5e0dcb4448d440eb28f943ffe/research/ramanujan_angular_transpose_terminal_mixed_layer_digit.md). An active reciprocal mark is a nonzero aggregate from w_b modulo p. At least ρ roots are active, and each active parent forces at least c children in the next actual output support, since lower inputs are constant along those children and cannot cancel the degree-j term. This gives s_d≥Q at each layer by the [individual-layer argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c9818bde29ef11e9e601f96d346e19dfe90fa4b7/sources/scalar-angular-prescribed-first-digit-each-layer-spill.md). The [top-only single-path construction](https://github.com/eliottcassidy2000/math/blob/bfc394b0908f6a07d8f43db9954cb4ad997df29f/research/ramanujan_angular_terminal_top_only_joint_spill_optimum.md) attains the claimed upper bound and also works for a charged prefix ending at D.

## The new step: use spatial interpolation before charging the top constant

Proceed by induction on D, with D=2 immediate. Assume a putative support below (D−2)A+Q. The prefix through D−1 forces s_D≤A−1=Q+δ−1. Since δ≤c, the at least ρ active roots have exactly one active depth-(D−1) ancestor apiece at the top of the charged prefix: an extra such parent costs c more. Each earlier depth consequently has one active path in each of those ρ roots.

Write the lower-input part of y_D, on the depth-(D−1) quotient, as
```
B_R + p^(D−2) F_(D−1)(w_(b−1)|_(D−1)).
```
Here R is the depth-(D−2) parent and B_R is constant across its p child directions. The top contribution is divisible by p^(D−1). If the displayed lower part is nonzero modulo p^(D−1) in an **inactive** depth-(D−1) direction, that entire p-child block is nonzero, in addition to the Q guaranteed marks elsewhere. This contradicts s_D≤Q+δ−1 since δ≤c<p. Thus it vanishes on at least p−1 child directions under every R.

One such vanishing already proves p^(D−2) divides B_R. Divide by p^(D−2), then reduce modulo p. A degree-≤j polynomial vanishes on at least p−1 points, hence is identically zero. Thus the lower input also vanishes mod p^(D−1) in the active block, and the leading coefficient forces **w_(b−1) totals at depth D−2 to be divisible by p**. This is why no hypothesis δ≤j is needed: an overfull *active* block is never charged separately; its constant is reconstructed from the empty directions.

For D=3 this already says that y₂/p, modulo p, is the top part (a single translated jth power at each active root) plus a projective degree-j word from the divisible root totals of w_(b−1). A nonzero projective word needs at least c+1 roots, so at least one is inactive, since ρ≤δ≤c. It would cost p additional marks, impossible since s₂≤A−1. Hence that projective word is zero, and s₂≥A, a contradiction. This proves the nontrivial base without invoking the old δ≤j criterion.

## Propagating the contradiction down the prefix

For D≥4 process d=D−1,…,3 backwards. At each step the later nonterminal layers already have cost ≥A. Use the induction hypothesis on the prefix through d−1 and the separate top lower bound Q; this bounds s_d by Q+2δ−1. In particular s_d<Q+p and s_d<p² (since ρ≤δ≤p/2 and c≤p−2).

At the first backward step, the term from w_(b−1) is divisible by p^(d−1) by the previous argument. All further lower terms together are constant on a depth-(d−2) block of p² labels. A nonzero value below p^(d−1) would cost p² marks, so it is excluded. Divide the entire lower input by p^(d−1) and reduce mod p: the resulting child-direction polynomial vanishes at all p−1 inactive directions, since a nonzero constant there would add p marks beyond Q. Therefore it vanishes everywhere. The top term alone gives s_d≥A, and the leading coefficient in this first backward step proves that w_(b−1) totals at depth D−3 are divisible by p².

Those p²-divisibilities persist under projection. In the remaining layers d≤D−2, the w_(b−1) term is consequently zero mod p^d. The rest of the lower input is constant on depth-(d−2) blocks, each of which contains inactive child directions. A nonzero value mod p^d would add p marks beyond Q and is again excluded by the support bound. Thus s_d≥A at every nonterminal layer, including d=2 where there is no further lower term. With s_D≥Q this contradicts the assumed saving. The entire argument is on the scalar support problem; it does not give a projective Lean lift.

Three archive connections: [the conic gluing test](https://github.com/eliottcassidy2000/math/blob/5d166dd83b23ddd696d09ea0fdd43f28cde41ded/research/scalar-angular-cross-fiber-carry-decoupling-and-conic-witness.md) uses the complementary idea of normals isolating a fiber; [the angular marked-visibility comparison](https://github.com/eliottcassidy2000/math/blob/9304b95a15bf64e48c3a12967169a1dfd522379f/research/scalar-angular-integral-forward-pair-visibility-all-depths.md) separates an observable from the integral carry cost; [the unique-fiber alternation dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ph-unique-fibers.md) is the analogous way to recover a missing local value without paying for an independent choice.
