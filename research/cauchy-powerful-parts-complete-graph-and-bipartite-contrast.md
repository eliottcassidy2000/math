# K₅ versus K₃,₃ in the powerful-part window model

For fixed distinct integer offsets a_i, let X_i be the sitewise powerful part at n+a_i. Put one threshold X_i X_j≥T on every edge of a specified graph. Denote by H_G the joint square-removal Euler factor for its vertex offsets, evaluated at (1/2,…,1/2). The graph uses the constraints; the offset set determines the factor. In natural density:

    K_m, m≥3:   ~ [2(m−1)/(m−2)] H_G T^(−m/4);
    K_(r,r):    ~ (r/2) H_G T^(−r/2) log T.

Thus K₅ gives (8/3)H_G at exponent 5/4 with no logarithm; K₃,₃ gives (3/2)H_G at exponent 3/2 with one logarithm. The triangle gives 4H_G, matching [Hardy's odd cycle](https://github.com/eliottcassidy2000/math/blob/9f0485c68d09537df88898f56b7b6493c0ced895/research/hardy-powerful-parts-odd-cycle-joint-tail.md); the square K_(2,2) gives H_G, matching the [even-cycle calculation](https://github.com/eliottcassidy2000/math/blob/8dec4d2e5215f3fbb44f71cd96f108d50c89680b/research/cauchy-powerful-parts-even-cycle-tail-and-alternating-split.md). On six sites adding the three missing cross edges to a hexagon halves its leading density constant (same offsets, so the Euler factor cancels).

## Complete graph: only the two smallest values matter

Use the square carrier X_i=u_i b_i² and translate the log variables to y_i=log(b_i√u_i)−(log T)/4. The constraints become y_i+y_j≥0, and after taking out the factor T^(−m/4)∏√u_i the integral has density exp(−Σ y_i). Pick the unique minimizing vertex (ties have zero Lebesgue measure) and write its value z. All other y_i must be at least max(z,−z)=|z|; then their mutual constraints are automatic. The integral is

    m ∫ exp(−z−(m−1)|z|) dz
      = m(1/m+1/(m−2)).

For fixed correction u the truncation at y_i≥log√u_i−(log T)/4 disappears by ordinary dominated convergence; the same full integral uniformly bounds it. Box comparison and the absolutely summable correction give the density, exactly as for the odd cycle. The same computation shows that conditioned on all edges passing, the minimum vertex is uniform; the centered minimum z is nonnegative with probability (m−2)/(2(m−1)), and conditional on its sign its magnitude is exponential of rate m or m−2, respectively. The remaining y_i equal |z| plus independent rate-one exponentials. In original log units the centered values are 2y_i.

## Balanced complete bipartite graph: two shores, one free coordinate

Pick the unique minimum in each shore, with centered values v and w, and write the residuals at all other vertices as nonnegative numbers. Every edge passes exactly when s=v+w≥0. The Jacobian for (v,s) is one and the density factors into exp(−rs) times independent rate-one residuals. There are r² choices of minimum vertices. For fixed s, residuals and correction u, the available v-interval from the vertex lower bounds has length K+O(1), where K=(log T)/2, and uniformly its length is at most K+s+sum of residuals. Hence the limit divides by K and integrates exp(−rs), producing r²/r=r. This is the same monotone-box lattice squeeze as for the even cycle: the bounded-coordinate boxes contribute only O(1) alternating length at fixed u; the large-coordinate relative error tends to zero. Absolute domination is by a constant times ∏√u_i.

Conditioned on the exceedance, the vertex log shares on opposite shores become U and 1−U, U uniform on [0,1]. Independently, the smallest edge log overshoot is 2s, exponential of rate r/2. The other edge overshoots are obtained by adding the two incident residuals (each non-minimum vertex has an independent rate-1/2 residual, and both minimum residuals are zero). This separates the free alternating mode from the shared edge overshoot; the added chords do not remove the logarithm, but do remove half of the leading hexagon region at r=3.

Fixed-offset natural density is taken first. Neither result controls a pointwise maximum in Erdős #367/#935.
