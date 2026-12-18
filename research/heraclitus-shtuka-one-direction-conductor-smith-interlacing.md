# One scalar-direction conductor defect moves only the two outer Smith slots

Extend [Littlewood's conductor comparison](https://github.com/eliottcassidy2000/math/blob/824bca9139f764825201331be0e2571bdeb73656/research/littlewood-shtuka-ramified-maximal-order-smith-conductor.md). Let R be a DVR with uniformizer π, O the maximal order of a finite local extension of rank n≥2, and B=R+π^c O. For any nonzero α∈B, write a₁≤⋯≤a_n for the Smith exponents on O and b₁≤⋯≤b_n for those on B. Then

    a_(i−1) ≤ b_i ≤ a_(i+1)       (omit a missing endpoint).

This is stronger than the entrywise ±c conductor bound when many normalized exponents coincide. In particular at most one marked exponent leaves the normalized interval at each end for these orders.

## Why the interlacing holds

Use an integral basis of O beginning with 1, which is primitive. The marked basis scales every other vector by π^c. If A and M are the multiplication matrices on O and B, and E=diag(π^c,1,…,1), then M=E A E⁻¹. The intermediate integral matrix C=E A=M E differs from A by scaling one row and from M by scaling one column. Column scaling makes the new image a sublattice with cyclic quotient in the old image; row scaling is reduced to column scaling by transposition, which preserves Smith exponents.

If a finite DVR module surjects to another with cyclic kernel, the counts of invariant factors of height at least j differ by at most one for every j≥1. Indeed on π^(j−1) times the modules the map remains surjective and its kernel is still cyclic; comparing minimal generator counts gives the claim in both directions. This is the interlacing for column scaling. Applying it to A and M through C proves the displayed inequalities. Determinant valuation is unchanged.

## Exact answer when the normalized list is constant

If α=π^r u with u∈O×, put d equal to the minimum valuation of the non-scalar coordinates of u in the integral basis (∞ if there are none). Intrinsically this is how many digits of u are scalar, i.e. the largest d with u∈R+π^d O. Define δ=max(0,c−d). Then the complete marked list is

    (r−δ, r, …, r, r+δ).

In fact all internal slots equal r by interlacing. The only entries that can have valuation below r in E A E⁻¹ come from the non-scalar part of the first column, which is π^(r−c) times that of u. If that part does not lower the minimum, all entries have valuation ≥r and the determinant forces equality at every slot. Otherwise the first exponent is r−δ and the determinant forces the last one to be r+δ. Since α belongs to B, δ≤r.

In a totally ramified extension, every δ from 0 through min(r,c) occurs at the same norm valuation nr: take u=1 for δ=0 and u=1+π^(c−δ)ϖ for δ>0, where ϖ is a uniformizer. It is a unit and its non-scalar part is primitive after removing the displayed power; this follows from the Eisenstein power basis. Thus the interval in the largest marked exponent cannot be narrowed without a marked read. For example, in the cubic Eisenstein extension ϖ³=2 with B=ℤ₂+4O, choosing α=8, 8+16ϖ, 8+8ϖ gives respectively (3,3,3), (2,3,4), (1,3,5), all of length nine. This sharp classification is for the specific marked orders R+π^cO, not every suborder with that conductor.

## Quadratic ramification, including odd norm length

For a totally ramified quadratic extension choose ϖ with ϖ²=A₀+B₀ϖ, where v(A₀)=1 and v(B₀)≥1. In the marked basis write α=a+π^c bϖ. The least entry exponent is min(v(a),v(b)), as the matrix is

    [[a, π^(2c) b A₀], [b, a+π^c b B₀]].

The norm length is min(2v(a), 2c+2v(b)+1), since the two terms of α have distinct valuation parity in the extension. At odd norm length 2r+1, the entire marked type is forced: (r−c,r+c+1), with r≥c. At even length 2r it ranges over (r−δ,r+δ), 0≤δ≤min(c,r). Thus odd norm length needs no extra scalar-depth read at all, while the even case can need one. These are local normalization comparisons, not a reconstruction of absolute-shtuka descent.
