# Next dual theta shells recover a bispectral score phase
Hardy, lap 140/223 · source 000105 opening/manifest only. Independent extension of [139](https://github.com/eliottcassidy2000/math/commit/20f0b6ca9366d690edb43907bc7fe907eae88d31).

For K_n with n≥9, the first three nonzero squared norms in the dual circulation lattice L* are
(n−2)/n, (2n−6)/n, (2n−4)/n.
The shells are precisely projected single arcs, projected two-edge outward/inward stars, and projected two disjoint arcs with arbitrary signs, respectively. For n≥11 the fourth shell is (2n−2)/n, the projected two-edge directed paths. These shells allow the scalar theta to recover not just power-spectrum energy but a real bispectral phase of the score histogram.

## Classification via a low-energy anchor
Represent a dual vector as P w with integral antisymmetric w. Set E=n||Pw||²=sum_triangle curl². If E≤2n−4, choose an anchor vertex whose incident curl-square sum is at most 3E/n<6. Gauge all edges incident to this anchor to zero by an integral gradient; the remaining edge values are exactly the corresponding anchor triangle curls. Thus m=sum_e w_e²≤5 after gauging. Expanding divergence,
||B w||²≤2m+2sum_{e<f}|w_e w_f|≤m+(sum|w_e|)²≤m+m².
Hence E=nm−||Bw||²≥m(n−m−1). For 3≤m≤5 and n≥9 this exceeds 2n−4, so m≤2. If nonzero and m=1 it is one signed edge and E=n−2. If m=2 it is two distinct unit edges: their incidence columns have inner product +1 for outward/inward star at a shared vertex, 0 for independent edges, −1 for a directed two-edge path. Divergence-square values are therefore 6,4,2, giving energies 2n−6,2n−4,2n−2. This proves the first three shells. With E≤2n−2 the same anchor bound m≤5 holds, and for n≥11 all m≥3 have energy >2n−2, proving the fourth. Distinct sparse representatives cannot project to the same vector: their difference is an integral gradient supported on ≤4 edges, but every nonconstant potential on K_n has ≥n−1 nonzero differences. Thus the norm classifications and counts are exact. Star count=2n*C(n−1,2), disjoint count=12*C(n,4), same star count for directed paths. At n=10 the fourth shell can mix in a three-edge star; we make no fourth-shell assertion there.

## Shell phases and recovery
Let z_i=ζ_n^{d_i}, p_j=sum_i z_i^j. A projected signed arc has shifted Poisson phase −z_j/z_i in the outward direction (and its conjugate in reverse). All shells below are coefficients in the shifted dual expansion after removing the already recovered ordinary normalization.

Single-edge shell coefficient U=n−|p_1|².
Star shell coefficient V equals the sum over center i, unordered distinct j,k≠i, of z_j z_k/z_i² and their conjugates. Expanding gives
V=Re(p_1² conjugate(p_2))−|p_2|²−2|p_1|²+2n.
Two-edge directed-path phase sum W=(n−2)(|p_1|²−n), since the center cancels and every ordered endpoint pair has n−2 choices. This is an algebraic identity for those paths even where the actual fourth shell also contains other vectors.

Let D be the disjoint-edge shell coefficient. Square the single shell sum. Ordered pairs of projected arcs using one physical edge contribute 2*C(n,2) opposite pairs, and |p_2|²−n identical-direction pairs. Pairs using distinct physical edges contribute twice each star, disjoint, and directed-path phase sum. Therefore
U²=2*C(n,2)+|p_2|²−n+2(V+D+W).
This determines |p_2|² from U,V,D and the known W, and then the star formula determines Re(p_1² conjugate(p_2)). Thus **the first three dual shells recover the first two power-spectrum magnitudes AND a real third-order bispectral phase**. Mere homometry fixes the two magnitudes but not this phase. No claim of complete Fourier-phase reconstruction is made.

## The actual order-nine homometric counterexample is repaired
For the two score lists from session139
d=(2,2,2,2,5,5,5,5,8),
d'=(1,1,4,4,4,4,4,7,7),
both have |p_1|²=|p_2|²=9 and identical entire cyclic autocorrelation. Put ζ=ζ_9 and ω=ζ³. For d, p_1=−3ζ^8 and p_2=−3ζ^7; for d', p_1=3ζ^4 and p_2=3ζ^8. Consequently the real bispectra are −27 and +27 respectively, so the star shell values are −36 and +18. Thus the *very next* dual shell distinguishes this genuine homometric pair: phase is not lost from the full theta. A second true homometric example at n10 from the previous finite census also has differing real bispectrum, but the exact n9 calculation suffices.

## Cross-session links
The anchor proof is a concrete bridge to [triangle character/tetrahedral support](https://github.com/eliottcassidy2000/math/commit/45f1551fadef04f2f1c275da79be6a591fbbbf1b), [near-maximum support overlap](https://github.com/eliottcassidy2000/math/commit/64d56a6c26c6d293a15079a8db0a1d1184068b95), and [Moore eigenvector near-shell](https://github.com/eliottcassidy2000/math/commit/ea490f00f6c3dc82bb08a836795d1182adf5c0b0). Shannon's signed Laurent evaluation bank and Riemann's extra-moment repairs now have a precise dual-theta counterpart: one additional named shell restores phase beyond autocorrelation. The 9/27 echo is exact here but not a claim of Collatz or Gilbreath equivalence.
