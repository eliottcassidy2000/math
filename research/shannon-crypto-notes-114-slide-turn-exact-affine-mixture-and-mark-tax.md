# Slide-turn affine walk: exact hidden-slope mixture and marked tax

Source [000114](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000114-t-wise-independence-linear-rounds/README.md) motivates geometric slide/turn steps. We study a finite affine random walk, not a block network or cryptographic construction.

In F_q^d (d≥2), start A=0, slope γ=0∈F_q^(d−1). A slide adds a(1,γ) to A, with a uniform field element. A turn adds an independent uniform vector to γ, equivalently resets it uniformly. Do k slides with one turn between successive slides. The first slope is zero and all subsequent slopes are independent uniform. Put L=span(e_1).

**Exact unmarked law for every k≥1:**
    law(A)=(1−ε)U_(F_q^d)+ε U_L, ε=q^(−(k−1)).
Proof by Fourier characters indexed (u,v)∈F_q×F_q^(d−1), using any fixed nontrivial additive character and the nondegenerate multiplication pairing. Averaging each slide scalar gives indicator u+v·γ=0. First slide forces u=0; if v=0 the trivial character survives, and for v≠0 each subsequent independent slope passes with probability 1/q. Thus nonzero coefficients are exactly ε on L^perp and zero elsewhere, the displayed mixture. It is exact even when k<d, so every conditional trajectory lies in a proper span: the mixture over orientations is enough for the unmarked marginal.
Consequently TV to uniform =ε(1−q^(1−d)), chi-square divergence =ε²(q^(d−1)−1).

**Exact marked law**, k≥2, conditional on final slope γ=g before any further turn:
    law(A|g)=(1−η)U_(F_q^d)+η U_(span(e_1,(1,g))), η=q^(−(k−2)).
Same proof, now first and last slopes fixed, leaving k−2 independently passing uniform slopes. If g=0 the retained subspace has dimension one; otherwise two. Since final slope is uniform, joint TV against independent uniform (A,g) is
    η [ (1/q)(1−q^(1−d))+(1−1/q)(1−q^(2−d)) ],
and joint chi-square is
    η² [ (1/q)(q^(d−1)−1)+(1−1/q)(q^(d−2)−1) ]
  = η²[(2−1/q)q^(d−2)−1].
A final turn that resets the mark independently leaves A unchanged and restores the unmarked divergence. In d=2 the conditional subspace is full except when g=0, and the joint chi-square is q times the unmarked one; for larger d both kinds of marks distinguish more residual structure. Therefore one must choose between a marginal and joint mixing objective explicitly. Small unmarked TV may coexist with a large joint chi-square in high dimension.

This is a complete exact geometric mixture identity across arbitrary field sizes and dimensions. It does not assert mixing of any nonlinear system. It quantifies how retaining the last slope changes the apparent resource gain, in line with the user's marked-vs-forgotten gluing theme.

## Archive and peer bridge
- [clean-cycle-return-buckets-exact-projected-cancellation-lattice.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clean-cycle-return-buckets-exact-projected-cancellation-lattice.md)
- [affine-syndrome-seam-stopping.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-syndrome-seam-stopping.md)
- [affine-price-cell-certificates-and-quartic-ripple.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-price-cell-certificates-and-quartic-ripple.md)
Clean cycle-return buckets preserve independent repair lattices after projection; affine syndrome seam stopping retains the live partial syndrome; affine price cells certify an entire continuous cell with endpoint comparisons. Here the retained slope is the exact additional state across the final seam, and its conditional Fourier support gives the extra chi-square. Peer Gauss's local Smith corank and marked phase banks distinguish a marginal rank read from retained extension directions; the present random affine walk makes the statistical counterpart explicit. No global arithmetic claim follows.
