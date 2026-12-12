# A local density rule extends the two-rank Smith formula to (p−1)(d−1)+1 directions

The [three-slot Smith law](https://github.com/eliottcassidy2000/math/commit/f98e8c550db229b612f973854d3d2979c160e8c3) and [2p−1 direction isolation](https://github.com/eliottcassidy2000/math/commit/b29eb037158501eacbe820dcac88306fb5ff7cb6) suggest using local span density rather than the overall bank size. Here is a precise sufficient criterion, with a sharp-size family of examples.

Let D be distinct projective directions in F_p^d. Suppose every positive-dimensional linear subspace W with some direction of D satisfies
```
|D ∩ P(W)| ≤ 1 + (p−1)(dim W−1).
```
Then the earlier **same** two ranks and three-slot multiplicities apply, even for banks of size (p−1)(d−1)+1. There is no complete projective line under this condition and no extra common fractional digit.

**Why density buys a joint isolation.** Fix target v and project every other direction to F_p^d/<v>, retaining its label even if projections coincide. For any subset F of these projected directions, pull its span back to a subspace W containing v. The hypothesis says |F|≤(p−1)rank(F). By [Edmonds's matroid partition theorem](https://nistdigitalarchives.contentdm.oclc.org/digital/collection/p16009coll6/id/88240/), these labels partition into at most p−1 independent groups. Each group before projection spans a subspace not containing v, so one translation can annihilate *all* its marginals but not the target's. The corresponding at most p−1 cyclic differences force each target coefficient array in the p-inverse augmentation lattice, exactly the single-digit hypothesis used in the index proof. The dual image bound and the two-rank Smith formula therefore follow unchanged. More generally the largest local ceiling |F|/rank(F) at a target is a concrete bound on its individual cyclotomic isolation budget.

## Exact large pencil bank

Take anchor e₁ and directions e_i+a e₁ for i=2,…,d and a∈F_p^×. There are k=1+(d−1)(p−1) directions. A subspace not containing e₁ meets each pencil in at most one point and those points are independent in the quotient, so the density rule holds. If it contains e₁, a pencil it meets lies entirely in it, and at most dim(W)−1 such pencils fit. Thus this bank saturates the bound at the ambient level.

For degree j≤p−2 the monomial evaluation rank is 1+(d−1)j: on each pencil the private monomials evaluate 1,a,…,a^(j−1), and the shared pure anchor monomial is distinguished by its value at e₁. Hence the pullback rank is
```
a=(p−1)+(d−1)(p−2)(p−1)/2.
```
For each mixed block with degrees j and p−1−j positive, sum over a∈F_p^×. Among private rows only the two constant-in-a rows pair, giving −1 on each pencil. Private–anchor pairings vanish since their power sums are strictly between 0 and p−1. The shared anchor–anchor pairing is 1−(d−1)=2−d in F_p. Consequently its rank is d−1+ε with ε=1_(d≢2 mod p). The block with constant output has rank one because its private constant rows sum to −1. Thus the projection numerator rank is
```
b=1+(p−2)(d−1+ε).
```
These are the two inputs to the full Smith formula. For example, at p=5,d=4 this gives 13 directions and gluing (Z/125)^13 ⊕ (Z/25)^30 ⊕ (Z/5)^9. The point-board replay yields valuation bins (13,30,9,572) mod125, with 52 nontrivial factors as predicted.

The anchor here has an exact constructive job: it shares the degree-j pure monomial across every pencil, but the sum of those contributions can cancel at d≡2 mod p. It gives a finite perspective/seam mechanism, not an absolute-shtuka construction.
