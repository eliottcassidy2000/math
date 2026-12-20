# Four marked linear forms give a near-cubic-root carry gap on any fixed prime set

Fix a finite set S of odd primes. For every ε>0, every non-reflected shortest five-site antidiagonal tie whose base q is supported on S has

    Δ+O(1) ≳_(S,ε) q^(1/3−ε),    Δ=4h/3−s, h=(q−1)/2.

The constant is ineffective. This improves the [one-sixth-power restricted-denominator argument](https://github.com/eliottcassidy2000/math/blob/e46f0d27e5bbf6402c04e02baba585e7607a6ddf/research/shannon-pascal-five-site-fixed-prime-set-ridout-gap.md) by retaining four linear forms in one integral frame. It includes H=28, the rational profile, as well as all seven irrational profiles. The prime set must be fixed, not just bounded in cardinality.

## Keep one of the two even slots at each prime

The [pointwise endpoint gap](https://github.com/eliottcassidy2000/math/blob/f49bd79e1bb7867a5b9e846a9800fe1b0f2f4c4e/research/pascal-five-site-endpoints-square-root-gap-all-bases.md) makes it enough to consider a central-2 sequence with M=1+|Δ|≪q^(1/3−ε). Orient and fix H∈{14,16,…,28} as in [the subroot quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md). Use the integral vector

    x=(q,a,b,1).

The other two digits are linear forms on this same frame:

    d=2q−9b+(H/2)·1,
    e=2q−8b−a+(H/2−2)·1.

At each p∈S take four forms q,a,e and whichever of b,d has higher p-adic valuation. There are only finitely many choices for the entire bank. Either set of forms is linearly independent: after q and a are fixed, the determinant in the remaining columns b,1 has magnitude |H/2−2| or |H/2−18|, both nonzero. The exact trace gives q|abde. Furthermore if v_p(q)>v_p(H), the relation H=18b+2d−4q forces at least one of b,d to have valuation at most v_p(H). If v_p(q)≤v_p(H), the inequality below holds without checking the smaller valuation. Thus in both cases

    v_p(ae)+max(v_p(b),v_p(d)) ≥ v_p(q)−v_p(H).

The product of the four p-adic absolute values, over p∈S, is at most C_H q⁻². This is the finite joint ledger behind the [two named modulus banks](https://github.com/eliottcassidy2000/math/blob/fa2d9c8aa5866d7fc60455db458c52da822a3bce/research/pascal-five-site-unitary-divisor-bank-gap.md): discarding the less divisible even slot costs only a bounded coefficient factor, not another full power of the offset.

At infinity choose q, a−αq, 6b−q, 1, where α=u_H/2 is the selected algebraic limiting split. These four forms are independent. The [normalized trace error](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md) gives |a−αq|=O(M²) since the chosen root is simple; |6b−q|=O(M). Thus the archimedean product is O(q M³). Using all places, the product is O(M³/q), at most q^(−δ) for some fixed δ>0. Since our vector is primitive (last coordinate 1) and of norm comparable with q, [Schlickewei's p-adic Subspace Theorem](https://doi.org/10.1007/BF01184304) puts all sufficiently large points into finitely many proper rational subspaces for each of the finitely many banks. In particular an infinite sequence has a fixed nonzero rational linear relation among q,a,b,1.

## The rational hyperplanes cannot hold

Divide the relation by q and take the limit (1,α,1/6,0).

- For H<28, α is irrational. The coefficient on a must vanish, leaving either an impossible nonzero constant or a fixed value of 6b−q=T. Fixed T and H force bounded Δ, excluded by the [squarefree genus-one slice theorem](https://github.com/eliottcassidy2000/math/blob/b20bfbb05aedf32d0e58ec57d9f09ba8089b68d5/research/pascal-central-edge-elliptic-slices-and-unbounded-gap.md).
- For H=28, α=1/6. A relation not fixing T has nonzero a coefficient, so a−q/6 is an affine function of T. This puts **both** large odd slots within O(M) of their rational limiting positions: a=q/6+O(M) and e=q/2+O(M) by the exact ledger. Put R=q−2d and T=6b−q. With 6P=Hq−4RT the exact trace relation is
  `H ae−12(ab+de−bd)=(4RT/q) ae`.
  On the left the q² terms cancel at (a,b,d,e)/q=(1/6,1/6,1/2,1/2), leaving O(qM). On the right ae≍q², and R=3T−H, Δ=(8R−H−12)/18. Since fixed offsets were excluded, T→∞ on the proposed sequence; hence RT≍M². The right side is of order q M², a contradiction.

This closes the finite-subspace alternatives, proving the theorem. The method uses a real and a p-adic comparison on the same four-dimensional integer frame, without asserting an effective hyperplane-height bound; that distinction is the [atlas's one-height test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). It is a formal carry result, not a prime-gap estimate or an effective general subspace theorem.
