# Six-color Petersen bank: an exact stability bound and an integral cut decoder

This refines the [optimal-bank rigidity and catalog](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) using the [odd-color two-cut representation](https://github.com/eliottcassidy2000/abstract-structures/blob/a0d1f5c16afca93d694b2164204f4f6caf6c39ee/abstract-concepts/odd-color-closed-circuit-full-block-law.md). The six vertices index the five physical colors and one distinguished zero. Here weights are **report multiplicities**, not the unknown color phases or physical edges of Petersen.

## Sharp stability in traversal units

At target distance 8k, any feasible bank of traversal cost 100k+E satisfies
```
max_e |w_e-k| <= E/4.
```
In particular costs 100k+1 through 100k+3 cannot occur for any feasible bank. Equality is attainable for E=4t whenever 0<=t<=k.

Let M index the 15 pairs by the edges of K6, with M_ef=1 when e and f intersect in exactly one vertex. Then c=Mw is the vector of two-vertex cut weights. M is symmetric with row sum 8. Any two distinct pairs have four common neighbors (for adjacent pairs: three pairs through their common vertex and one joining the other endpoints; for disjoint pairs: the four joining choices). Hence
```
M^2=4I+4J,        M^(-1)=(2M-J)/8.
```
Thus the centered map is *exactly* a twice-isometry: ||c-mean(c)||_2=2||w-mean(w)||_2. For the stability assertion, let s=c−8k·1≥0, and T and S be the sums of its cuts containing and not containing the distinguished vertex, respectively. The direct double count in the rigidity note gives E=(3T+S)/2. Every entry of 8M^(-1) is ±1, so ||w−k·1||_∞≤(T+S)/8≤E/4.

For sharpness put the entire slack 8t on one cut j *not* containing the zero vertex. The resulting weights are k+t on the eight crossing edges and k−t on the other seven. They meet all binary constraints and cost 100k+4t; verify feasibility over arbitrary additive abelian groups with the [twenty-test criterion](https://github.com/eliottcassidy2000/math/blob/46cca2ef694092faa38f651e3b3506474a6b0ba8/research/hardy-petersen-closed-circuit-twenty-test-criterion.md). A ternary support consists of all five singleton types plus the six pairs among four same-mark colors. It meets the eight crossing edges in six when both endpoints of j are in the four colors, and five when one endpoint is the exceptional color. Its hit weight is therefore 11k+t or 11k−t, both at least 8k.

## Integral information: the exact testing lattice

An integer vector c comes from integral report weights precisely when (2M−J)c vanishes mod 8. The Smith diagonal of M is
```
1 (four), 2 (six), 4 (four), 8 (one).
```
Indeed |det M|=8·2^14 from the square identity and the constant direction. Modulo 2, M=B^tB with B the unsigned vertex-edge incidence matrix. Its image is B^t of the even-total subspace in F_2^6, whose kernel is the constant line and hence whose rank is four. The nonzero images are cuts of size 8, since an even nonconstant shore or its complement has size two. The inverse shows every Smith factor divides 8; 8M^(-1) mod 2 is the all-ones matrix, of rank one, so exactly one factor is 8. The determinant then fixes the remaining counts. Nonnegative multiplicities impose, in addition, the sign test (2M−J)c >= 0.

## Transfer and boundary

The [Paley torus full versus winding-only audit](https://github.com/eliottcassidy2000/abstract-structures/blob/102686e568093f3996985530d657ee045faf54b3/concepts/guarded-computation/paley-seven-torus-exact-sparse-physical-edge-banks.md) distinguishes a projected quantity from the whole register: here centered cuts miss exactly a common additive shift. The [Heawood erasure lattice](https://github.com/eliottcassidy2000/math/blob/04a48120501870767e0e8e21ede9d63119e46ec7/research/weil-heawood-erased-graph-syndrome-torsion-all-supports.md) is a separate example where a real inverse does not imply integral recovery. The [Hardy–Littlewood fixed-window curvature](https://github.com/eliottcassidy2000/math/blob/c1a9ad9ac683857ecbe143e31a6b8f77abe5f0e5/research/weil-hardy-littlewood-triangle-deficit-three-window-curvature.md) illustrates a related but distinct danger: balancing named channels around their own average does not control the common arithmetic offset against an external reference. Even perfectly equal two-cut reports can be uniformly too high. This proves finite quantitative stability, not a bound on the prime-pair discrepancy.

AI-assisted derivation. Independent finite check constructed M and verified all 225 entries of M^2 and all 16 words of its binary image.
