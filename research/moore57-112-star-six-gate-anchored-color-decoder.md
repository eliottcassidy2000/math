# Six anchored binary gates recover the 112-site star witness colors

Conditional on a 112-site remote component in the [49-leaf star chart](https://github.com/eliottcassidy2000/math/blob/f4929206eb8043269edf28de38076e9cb5c060c7/research/gauss-moore57-star-no-56-remote-component.md), this answers the [marked-color question](https://github.com/eliottcassidy2000/math/blob/987e5571106cc0eef0144ef662f2029e8398b7f4/research/gauss-moore57-star-112-pair-register-forced-triangles.md). The residual adjacency H determines the uncolored pair graph K. A single fixed anchor, at most 49 six-bit seam records, and one six-bit marked pairing per remaining edge recover the entire 49-color edge factorization. One retains all colors when a composition actually asks for them; no witness names beyond their branch colors are stored by this decoder.

Let N be the binary vertex-by-witness incidence in the [exact pair register](https://github.com/eliottcassidy2000/math/blob/7bd25ce65e0ec73718c08815d06b0eb051b9cf70/research/moore57-112-star-component-pair-register.md). Each witness column contains its two contacts. Number the colors 0,…,48 and fix a remote anchor a. For a subset S of colors use D_S, diagonal on the witness columns with entries one just on the chosen colors. Write K_S for the edges of K with colors in S. Then over F2,

    N D_S Nᵀ = (|S| mod 2) I + K_S,

because one edge of each color meets each vertex. Write r_u=e_u+e_a. On distinct u,v different from a, the *calibrated* anchored pairing is

    B_S(u,v) = r_uᵀ N D_S Nᵀ r_v + (|S| mod 2)
             = K_S(u,v) + K_S(u,a) + K_S(a,v).

Choose the six gates S_j of colors with bit j set; yes, color zero has no positive gate. The support K is known independently, so edge zero is still distinct from absent edge.

For every u adjacent to a in K, choose a site w in a's native row with w≠a,u and K(u,w)=0. There are exactly seven nonneighbors of u in that row: each K vertex has degree seven into each other native row, and here the row has 14 sites. Thus the auxiliary site always exists. The entire native row of a is K-independent, so K(a,w)=0 as well. Consequently the six values B_S(u,w) recover the color of au directly, with no circular use of a color. For u outside that anchor's K-neighborhood the seam already vanishes, so there are precisely 49 such queried calibration pairs. Finally for each known K-edge uv not incident with a, XOR the stored seam labels for u and v into the six values of B_S(u,v). This recovers the marked witness color. One can also turn this around as a consistency check: invalid codes, or repeated colors at a site, reject the proposed read even if its uncolored spectrum passes.

This uses the same staged cancellation as the [fixed-anchor grid decoder](https://github.com/eliottcassidy2000/math/blob/991f5b82b6275197c70ddb1bfaa3c6be1ae57a03/research/moore57-single-anchor-binary-plaquette-decoder.md) but trades majority voting for a deterministic pair of known zeros. The geometry supplies those zeros, not any generic 49-regular graph model. The six gates are just the binary code length for 49 possibilities; this does not assert a global information lower bound when colors on different edges are coupled. It does not exclude the 112 case or decide Moore–57 existence.
