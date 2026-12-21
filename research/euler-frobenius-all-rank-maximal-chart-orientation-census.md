# Exact orientation census of maximal Frobenius charts at every even rank

Combine [the all-rank support profile](https://github.com/eliottcassidy2000/math/blob/a31020ef2901fc41c0ec1c6ec5a45210eedbdc1a/research/euler-frobenius-all-even-rank-profile-dyadic-capacity.md), [the centralizer orbit count](https://github.com/eliottcassidy2000/math/blob/bc659469c539b918f42053980e9abf65fa24fb8b/research/frobenius-all-rank-square-form-centralizer-orbits.md), and [the orbit-product lift test](https://github.com/eliottcassidy2000/math/blob/8dd3a2e4e8b668740f39a5ed3341d83b1bba7d6d/research/frobenius-universal-orbit-product-square-form-realizability.md). Here all addresses are named, and equivalence is by vertex switching only, not relabeling.

Fix rank 2r≥2 at ambient dimension n≥2r, and put L_i=the least power of two at least n−i. Define lane sizes s_i for the maximal support at this rank:
- s_i=2^(n−i−2) for 0≤i<r−1.
- s_(r−1)=2^(n−r).
- s_r=2^(n−r−1), except set s_r=0 when n=2r is a power of two, including n=2.
- all other sizes vanish.

Let o=Σ_i s_i/L_i and let δ=1 if some i with s_i>0 has n−i a power of two, else 0. There are exactly
    2^(r−1) distinct maximal supports, and 2^(r−1+o−δ) maximal oriented charts modulo switching.
In the full-rank case δ=1 always: away from dyadic n there is a power of two strictly between n/2 and n, and at dyadic n the valuation-zero rollover is retained.

To justify the support count, a rank-2r polar form has radical t^(2r)V by Jordan invariance. Its square form vanishes there: q(tx)=B(x,tx) and every vector of this radical is a t-multiple. Thus all forms are pullbacks from the quotient. The high forms there are exactly 2^(r−1), with the full positive support uniquely maximizing unless the dyadic obstruction occurs. At full dyadic depth n≥4 there the unique cheapest deletion is the middle valuation r, and the other forms have positive size only 2^(n−1)−2^(r−1), so cannot tie. Different high forms still produce different repaired supports: their q values agree on t^rV for the entire family, so agreement on the unrepaired complement of that subspace would imply agreement everywhere. For n=2, the unique high form allows the two valuation-zero directions, while the low form only allows the deepest direction.

Each maximal support spans V because its size is at least 2^(n−1). Hence its signed translation extension has a well-defined canonical square form, and it makes sense to count only chart orientations with that form. In the dyadic repair, no second form of the same rank and maximal size yields the same support; in the unbroken case the support is exactly q=1. As in the earlier switching-class argument, fix a marked copy of the extension. The candidate lifts of J modulo conjugation by the linear sign characters form two classes, distinguished by their value on the deepest vector. Each rollover demands a particular value, and all present demands agree by realizability, so there are 2−δ admissible lifts. Each gives 2^o sign choices, and its residual invariant linear character acts freely because valuation zero is present. Therefore the orientations per maximal support are 2^(o−δ), giving the formula.

For example, at full rank n=8 the maximal pure support has lane sizes 64,32,16,16,0,0,0,0. There are eight marked supports, each with o=16 and δ=1, giving 2^18 total switching classes. This counts only the indicated full-rank optimal charts, not arbitrary supports of size 128.
