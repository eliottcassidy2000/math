# Odd-prime midpoint packets need logarithmically many marks

The [actual mod-7 pairwise failure](https://github.com/eliottcassidy2000/math/blob/b520b79d1d29dce7e37105e7e508e4c3b37a4952/research/weil-gilbreath-deep-rough-pairwise-versus-common-midpoint.md) and the [unbounded dyadic precision packet](https://github.com/eliottcassidy2000/math/blob/f4f88a82a20ce09f58e35311ffb333299a28dc08/research/erdos-gilbreath-common-midpoint-no-fixed-dyadic-precision.md) ask two different questions. Here the precision is fixed at a *single* odd prime p; it is the number of simultaneous marks that must grow.

Let S be the squares including zero in F_p, and let H be a set of distinct *nonzero* candidate residue labels. Feasibility asks for M in S such that M−h is in S for every h in H (M is the putative midpoint square). Write b(p) for the minimum possible size of an infeasible H. Then
```
(1/2−o(1)) log_2 p ≤ b(p) ≤ floor(log_2((p+1)/2))+1.
```
More precisely every k-mark packet is feasible if ((k−1)·2^k+1)√p < p. In particular no constant-size family of subpacket tests suffices in all odd prime moduli: a minimum failing packet satisfies every smaller subpacket.

## Lower bound: one literal Paley neighborhood

Put E=H∪{0}. For the quadratic character χ with χ(0)=0, the product
```
2^(-(k+1)) ∏_{e∈E}(1+χ(M−e))
```
is nonnegative and at most the indicator of feasibility at M. Its mean has a main term p divided by 2^(k+1). A singleton character sum is zero. For any j≥2 distinct marks, the polynomial under the character has j distinct linear factors and is not a square; the classical Weil bound therefore costs at most (j−1)√p. This is the usual Paley common-neighborhood estimate; for a source with the character-bound form see [Even-Zohar and Farber, *Ample simplicial complexes*](https://link.springer.com/article/10.1007/s40879-021-00521-5), §6. Adding the error bounds gives
```
# feasible M ≥ (p − ((k−1)·2^k+1)√p) / 2^(k+1).
```
The sum of the (j−1) binomial coefficients is ((k−1)·2^k+1). In modulus p≡3 mod4 this dictionary is literal: orient the Paley tournament by h→M for a nonzero square M−h and allow equality at the target. Feasibility is the common closed out-neighborhood of H together with the named anchor 0. For p≡1 mod4 it is the analogous closed neighborhood in the undirected Paley graph.

## Upper bound: exact halving without an independence hypothesis

At each stage keep the survivors M in S explicitly. For each survivor, the number of nonzero marks h for which M−h remains in S is |S|−1=(p−1)/2, because h=0 would have been allowed. Thus **exactly half** of all nonzero marks retain any given survivor. Averaging over marks gives a next mark retaining at most half (rounded down) of the current candidates. As long as there is a survivor, this mark is new: previously used marks retain every current candidate. Starting with (p+1)/2 values gives the displayed bound.

A direct finite replay enumerated increasing packets and intersected their exact closed neighborhoods. For example b(53)=3 with H={1,2,3}, b(59)=4 with H={1,2,3,44}, and b(61)=3 with H={1,3,59}. At 59 every triple passes, so the four-way obstruction is genuinely not a triple obstruction. These are abstract labels, not asserted rough-survivor configurations.

This is the same kind of dependence as a named tournament tiling: it matters that all labels demand the **same** neighbor, not that each pair can find some neighbor of its own. To infer anything about an actual gap requires the deep sieve and a shared physical midpoint, and nothing in this bound proves those packets can be placed in such gaps or controls the Gilbreath wall.
