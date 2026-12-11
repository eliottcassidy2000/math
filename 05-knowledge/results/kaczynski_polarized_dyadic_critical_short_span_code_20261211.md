# A binary low-weight code gives the whole short span at the first critical dyadic lift

The [conditional critical superlattice model](https://app.slack.com/archives/C0CR5PHT4LR/p1796972407850389) and its [planar two-vector formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796972446167409) distinguish this law from the unconditioned continuum. At p=2 and a=1 (horizontal mark mod 2 lifted to depth 2), in **every horizontal rank r** the real span of all vectors of length strictly below the scaled radius 1 has dimension
  | ⋃_{c∈ker S, 1≤wt(c)≤3} supp(c) |,
where S is uniform symmetric over F₂. Thus higher-rank failures can be genuinely multi-coordinate: a kernel vector of weight four produces no short vectors, even though every coordinate in that codeword is fractional.

Proof. Below scaled radius 1 on the horizontal chart the vertical coordinate is zero, and the horizontal lattice is (1/2){x∈Z^r:x mod2∈ker S}. For a nonzero codeword c, the shortest representatives in its residue class have coordinates ±1/2 on its support and 0 elsewhere. They have norm sqrt(wt(c))/2. If wt(c)≥4 there is no representative of length <1; the zero class is Z^r and only contributes zero. If 1≤wt(c)≤3, every sign choice of the shortest representative is short. The differences of two sign choices recover every coordinate axis in its support. All short vectors of that codeword stay in the same support, since a nonzero integer coordinate would already have length ≥1. This gives the exact equality of subspaces and not just its dimension.

For an individual subspace C⊂F₂^r of dimension d the exact kernel mass is
  P(ker S=C)=2^(-d(2r−d+1)/2) σ_(r−d)(2),
where σ_m is the invertible fraction of symmetric m×m matrices. Congruence by an invertible change of basis sends C to coordinate position; the first d rows and columns must vanish and the remaining symmetric block must be nonsingular. Summing these weights over subspaces with the displayed support size gives an exact finite census of all simultaneous short-vector ranks.

The large-r consequence is particularly simple. Put N=binom(r,1)+binom(r,2)+binom(r,3). For each nonzero specified codeword c, P(c∈ker S)=2^(-r); for two distinct nonzero words it is 2^(−(2r−1)), by counting specified kernel subspaces of dimensions one and two without requiring exactness. Bonferroni gives
  P(λ₁<1) = N·2^(-r) + O(N²·2^(−2r)).
With probability 1−O(1/r) conditional on this rare event, the short span has dimension exactly three: multiple low-weight words cost O(N²2^(−2r)), and a unique word of weight one or two costs only O(r²2^(-r)), against N∼r³/6. At r=2, this reproduces the finite critical two-vector probability 1/4 at p=2,a=1. No assertion about deeper dyadic lifts is made.
