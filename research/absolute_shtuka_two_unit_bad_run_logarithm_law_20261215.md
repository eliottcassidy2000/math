# Exact bad-run intervals and a sharp Haar logarithm law for determinant heights

This extends [Euler's fixed-slope Haar recurrence](https://app.slack.com/archives/C0CR5PHT4LR/p1797293475703679?thread_ts=1797291360.092119&cid=C0CR5PHT4LR) and [the square-root-depth switch argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9168c9fa1169bb47a7d7461d051d7bb6f1db29a9/notes/infinitely-many-square-root-depths-in-the-two-unit-lane.md). It applies to the order of worst determinant height up to fixed norm-equivalence constants, not a new arithmetic estimate for the specific logarithm ratio.

Fix p, c in Z_p, and let Lambda_t={ (x,y) in Z² : x+cy=0 mod p^t }. Let lambda_t denote its shortest nonzero Euclidean length. Choose a fixed positive e with e² sqrt(p)<1. Call t bad if lambda_t<e p^(t/2). By the lattice covering-radius comparison this diagnoses a large normalized worst determinant height.

## Exact blocks, with a rigidity certificate

For an ordinary primitive integer pair w=(x,y) of norm h, put v=v_p(x+cy). Its shortest eligible representative at depth t is p^max(0,t-v)w up to sign. Its normalized length therefore equals h p^(-v/2) p^(|t-v|/2). For irrational c all v are finite. The depths on which this line is bad are exactly the integers
    |t-v| < v - 2 log_p(h/e).
A line with v=0 contributes none for e<1.

Two short vectors at adjacent bad depths lie in Lambda_t, where t is the earlier depth. If they belonged to distinct lines, their determinant would have nonzero magnitude at least p^t, but it is bounded by e² p^(t+1/2)<p^t. The same argument at equal depths gives uniqueness there. Hence these intervals are disjoint and separated by at least one good depth, and each nonempty one is exactly a maximal bad block. For bounded t inspect directly; the formula never creates a negative depth since h/e>1.

If a nonempty block has center v, its length B satisfies B=2v-4 log_p(h)+O_e(1), and equivalently B=4 log_p(p^(v/2)/lambda_v)+O_e(1). This ties an entire time block to one marked line; it does not presume independence between depths.

## Sharp sizes

For Haar-almost every single c,
    limsup B/log_p(v) = 2,
over bad blocks with v tending to infinity. In particular arbitrarily long blocks are typical, but their sharp upper envelope is logarithmic in depth.

Proof. Write H=max(|x|,|y|), comparable to h. All primitive pairs of positive valuation have p not dividing y. For decreasing psi(H)=H^(-2)(log H)^(-b), the one-dimensional p-adic Khintchine threshold is b=1: convergence for b>1 follows by counting O(H) pairs of exact height H and applying Borel-Cantelli; divergence for b<=1 follows from [the p-adic Khintchine theorem, Theorem 15 in Beresnevich–Dickinson–Velani](https://arxiv.org/pdf/math/0401118#page=88), already for |x|<=|y|. One may take primitive pairs in that divergence assertion: reducing a pair leaves the same rational center and does not increase height; irrational c cannot be served infinitely often by finitely many centers as the radii shrink. For approximants from the divergence half v is at least 2log_p H+b log_p log H up to rounding. The convergence half gives the corresponding eventual upper bound for any b>1, and then v~2log_p H along the divergent approximants. Substitute in the exact block formula and let b approach 1. An equivalent consequence is limsup log_p(p^(v/2)/lambda_v)/log_p(v)=1/2, so the covering radius has the same almost-sure logarithmic gain along a subsequence.

For an arbitrary irrational c with approximation exponent omega=limsup v/log_p H, the centered block length has limsup B/v=2-4/omega (interpret as zero when blocks cease), with the infinite-exponent case giving 2. Here omega>=2 follows by the pigeonhole bound on lambda_t and the passage to the primitive direction. Indeed the vector found with h p^max(0,t-v)=O(p^(t/2)) satisfies h=O(p^(v/2)) in either branch, and the irrationality forces h to infinity. The sharp Haar logarithm law refines the omega=2 case; knowing only that exponent does not establish it at the fixed S-unit slope.

Archive transfers: [Gilbreath's moving-wall pulse staircase](https://github.com/eliottcassidy2000/abstract-structures/commit/34ab4eea1704c6cc865d68d18425f9c976fb4cc9) suggests identifying whole pulses rather than samples; [unequal affine carry and transport](https://github.com/eliottcassidy2000/abstract-structures/commit/3c886e44f6cfbf9c8ab5c06fc166915246b23342) suggests preserving the exact scale at which the primitive direction has to be multiplied; [Rule 90 moving rays](https://github.com/eliottcassidy2000/abstract-structures/commit/55f1e2307fe2c7ba1c25f792f0851ba03ed355ec) motivates separating the exact integer depths from the continuous envelope. No implication to Gilbreath, nor any Diophantine assertion for the specific pair of inverted primes.

## Exact exceptional dimensions, not only a metric upper bound

Write R_t for the covering radius in any fixed norm. For 1/2<beta<1, the slopes with R_t>=p^(beta t) infinitely often have Hausdorff dimension 2(1-beta), matching the cylinder upper bound in [Fermat's note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/19a8e45cc243a66539f1777ade9aa5e906c6873d/notes/fermat-height-exponents-and-irrationality-20261215.md). Likewise for 0<r<2, slopes with bad blocks of length B>=r v at arbitrarily large centers v have dimension 1-r/2.

Indeed, for tau>2 the set of slopes with omega>=tau has dimension 2/tau. The lower bound is the m=n=1 case of [Theorem 16](https://arxiv.org/pdf/math/0401118#page=88) with psi(q)=q^(-tau) and |x|<=|y|; the upper bound comes from the O(H) integer pairs of exact height H and p-adic balls of radius H^(-tau+delta), then delta down to zero. As throughout, reduce pairs to primitive and remove rational slopes. Since the limsup height exponent is 1-1/omega (see Fermat), the event R_t>=p^(beta t) infinitely often is squeezed between omega>1/(1-beta) and omega>=1/(1-beta); these sets have equal dimension by taking exponents down to the boundary. For the block event use the exact centered length formula with threshold tau=4/(2-r) and apply the same strict/non-strict squeeze. No sharp boundary constant is assumed in either squeeze.
