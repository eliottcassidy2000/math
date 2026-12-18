# The depth-three order-75 intersection is zero through weight 112

At p=5, e=2 in the original depth-three Witt model, the intersection of the three source-sector tests at raw order 75 is zero in every total weighted degree D≤112. It has a head-only witness in degree 114, so its first degree is **113 or 114**. This strengthens the [first-layer exclusion through 78](https://github.com/eliottcassidy2000/abstract-structures/blob/2a74bd83159d27f7af6142a870eef76de72bd255/abstract-concepts/witt-depth-three-shear-first-deficit-layer.md), without imposing or rotating any original separate slot caps.

The input is the [normal-form weight table](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md) and the [common basis for any two sectors in their collapsing slots](https://github.com/eliottcassidy2000/math/blob/a51bfa66ca0f7111ba0f5bd93684822a0797a787/research/ramanujan-witt-depth-three-common-sector-strict-ceiling.md). Write the three Witt slots as X,Y,U=X−Y, their head coordinates as x,y,u=x−y, their first tails as X1,Y1,U1 and second tails as X2,Y2,U2. In each slot the degrees are (1,5,25) and raw orders (2,5,0). The repair R has degree 50 and raw order 75, and is Z0^25 Z2 minus a nonzero multiple of Z1^10. Set a(k)=max(0,ceil((75−5k)/2)).

## Eliminate quadratic second tails

In any chosen pair both slot degrees must be at least 38. A slot with an ordinary second tail has degree at least 63; one with R has degree at least 50. Two second tails in one slot require at least 75 in that slot (even with R), hence at least 113 jointly. Consequently below 113 the only normal terms contributing to the quadratic second-tail part use one copy of R in each slot. In the X,Y chart this part is Q X2 Y2; in the U,Y chart it must be proportional to U2 Y2, with a lower-coordinate polynomial as coefficient. But the highest second-tail part of the Witt substitution sends X2 to U2+Y2, so Q also gives a Y2² term with nonzero coefficient unless Q=0. The change of lower coordinates is invertible. Thus the quadratic part vanishes. Within each pair its former coefficient determines all terms with two repairs, since it is the original coefficient multiplied by two fixed head powers.

## Eliminate linear second tails

Write the remaining linear part as Q_X X2 + Q_Y Y2. In a joint tensor basis of any pair, a contribution to a second-tail coefficient comes either from one R (deficit 25 from slope 2) or from one ordinary second tail (deficit 50). A total of k first-tail letters in that coefficient costs another 5k units of deficit. Thus 150+25+5k≤2D, implying k≤9. Every coefficient of Q_X with k first-tail letters is divisible by x^min(25,a(k)) and y^a(k): a repair provides x^25, and an ordinary second-tail term has the indicated head requirement; only Y head and first tail can contribute to the opposite valuation. The same argument applies to Q_Y with x and y exchanged.

Take the highest first-tail degree k of Q_X, if nonzero. In coordinates U,Y, it is exactly the top first-tail part of the coefficient of U2. At that top degree the transformation of the first tails is invertible linear over the head ring, so the U-sector requirement implies divisibility of **every original coefficient in that top part** by u^min(25,a(k)). The three head factors x,y,u are pairwise coprime. For the coefficient to exist we therefore need
```
D ≥ 25 + 5k + a(k) + 2 min(25,a(k)).
```
For k=0,...,9 the right side is 113,115,118,120,123,125,124,120,119,115. All exceed 112. The same test in the pair U,X rules out Q_Y; the coefficient of U2 there is −Q_Y after substitution. The Witt carries are lower in second-tail degree and lower in first-tail degree at the steps used here, so none enters these top-part arguments.

## Eliminate the two remaining digit levels

Let k be the highest first-tail degree of a putative polynomial now using only heads and first tails. In this subring the ordinary monomial basis computes raw valuation exactly: the leading residues of the collapsed head and first tail are algebraically independent, as are the noncollapsing residues in their chart. For each i+j=k the head coefficient of X1^i Y1^j is divisible by x^a(i)y^a(j). The top first-tail transformation in the shear is again invertible linear, and all shear coefficients at this tail degree are divisible by u^a(k), because every collapsing first-tail exponent there is at most k. Pulling back yields the same u-divisibility for each original coefficient. Therefore a necessary degree is
```
D ≥ 5k + a(i) + a(j) + a(k) ≥ 225/2.
```
The last inequality follows directly from a(h)≥(75−5h)/2 and i+j=k. Thus the first possible integer weight is 113. The polynomial x^38 y^38 (x−y)^38 has weight 114 and raw order 76 in all three sectors. The degree-113 boundary still needs a separate compatibility calculation; these bounds do not solve the final Lean certificate.

This uses the same asymmetric-information rule as the atlas card [Rotated pair bases need not glue to a third chart](https://github.com/eliottcassidy2000/abstract-structures/blob/14b62756466c470b6d7d44060909baa64430bc4e/abstract-concepts/witt-rotated-pair-bases-versus-three-sector-obstruction.md): retain a common named leading component and check its third view, instead of comparing standalone counts. The older [Bass cut-cycle factorization](https://github.com/eliottcassidy2000/math/blob/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b/05-knowledge/results/bass_cut_cycle_ramanujan_klein.out) is a methodological comparison, not an arithmetic identity for this filtration.
