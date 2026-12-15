# The terminal transpose digit and a forced spill to the top layer

Use the balanced rank-two transpose angular image at ambient depth b, odd p, weight 1≤j≤p−2. For an order-p^d output mark, write a proposed change as p^(2b−d−h) y_C. Thus h counts digits earlier than the isolated step and each layer uses its own scale. A primitive change means a nonzero y mod p. We allow all depths simultaneously.

1. If changes must be supported in depths ≤D, the largest h at which any primitive change can occur is exactly D (1≤D≤b).
2. At that terminal h=D, the exact leading-digit space, separately on each layer d≤D, is the homogeneous degree-j projective evaluation code on P¹(F_p), repeated constantly on level-one fibers of P_d. These choices are independent across d. A nonzero primitive word on layer d therefore occupies at least p^(d−1)(p+1−j) primitive marks there. This is a statement about leading support, not total support.
3. At h=b a primitive change on any shallow depth d<b can lift with no primitive changes on other layers and with no changes below d. But it must change a top-depth mark at a higher digit. In particular primitive support and actual support necessarily differ in any lift whose leading word is confined to a shallow layer.

The [single-layer transpose theorem](https://github.com/eliottcassidy2000/math/blob/48683f53e66a57b7ff3efe6cc5c958ba24f2801b/research/ramanujan_angular_transpose_single_layer_all_relaxations.md) gives all intermediate thresholds if the support is confined to one layer; the mixed-layer assertion here is only at the terminal relaxation.

## Normalize the actual inverse

Let Δ be diagonal with Δ_CC=p^(d_C−1). By reciprocity the normalized read matrix is M=(X_(ω^(p−1−j))^(dual B))^T Δ^(-1), and y must satisfy M y=0 mod p^h. Its inverse is p^(1−2b) Δ (X_(ω^j)^B)^T. In the inverse entry at depths d,e, the numerator carries p^(d+e−2) before the angular unit. A nonzero entry requires d+e≥b+1. Thus N=p^b M^(-1) is integral, and modulo p its only nonzero blocks have d+e=b+1. Such a block is precisely the elementary degree-j angular kernel at level one, repeated along both reduction fibers (up to consistent generator units).

For y with M y=0 mod p^b, write M y=p^b w. Then y=Nw, and conversely every such vector is admitted. Reducing N mod p establishes the independent leading-digit codes. A homogeneous degree-j form on the projective line vanishes at at most j projective directions unless zero, so the elementary minimum is p+1−j and is attained by a product with j distinct roots. If h>b, the same identity gives y=p^(h−b) Nw, excluding primitive entries.

## Exact cutoff and spill

Restrict the columns of M to layers ≤D. A row of original depth r≤b−D is zero. In the other rows put r'=r−(b−D). A column of depth d≤D is then evaluated at level r+d−b=r'+d−D≤r', so it depends on the row only through reduction to P_(r'). Removing repeated rows gives the full normalized matrix in ambient depth D exactly. The criterion M y=0 mod p^h is unchanged. Applying the terminal calculation to this smaller matrix proves the exact cutoff D.

At h=b a level-d leading word is attained via w supported entirely in reciprocal depth e=b+1−d. This gives no y coordinates below d since the pairing there is trivial. Mod p it gives only the desired level-d word, since N has just the anti-diagonal blocks. The cutoff with D=b−1 forces at least one changing depth-b coordinate. When d<b that coordinate cannot be primitive. This is a forced high-layer spill, not a projective Lean lift.
