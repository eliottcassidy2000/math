# Quantitative failure below the path–mirror phase budget

The [degree-versus-bits criterion](https://github.com/eliottcassidy2000/math/blob/f246b0757047bda63341dc02cd7776785b2cdf4d/research/path-mirror-phase-bits-versus-boolean-degree.md) can be made quantitative. In its full disagreement chart, suppose the base is invariant and fixes the common face, and keep k side bits of Boolean degree at most D, D≥2. If kD<q, then **at least 2^(q−kD)−1 nonzero disagreement vectors d fail to distinguish even the particular reflected pair x=0 versus x=d**. Moreover this lower bound is exact, with a single construction that distinguishes *every* reflected pair on all the other disagreement vectors.

For the bound, let δ_j(d)=F_j(d,d)+F_j(0,d). The Boolean polynomial
```
P(d)=product_j (1+δ_j(d))
```
has degree at most kD and P(0)=1. Its support is the set of disagreements where the specified phase pair collides. A nonzero Boolean polynomial of degree at most m≤q has support at least 2^(q−m). For a self-contained proof write P=P₀+x_q Q in its multilinear form. If Q=0 its support is twice that of P₀; otherwise every point at which Q=1 contributes one point over the two x_q values, and deg Q≤m−1. Induction gives the bound, with the case m=q immediate. Removing d=0 proves the claim.

To attain it, keep the quadratic invariant x²+dx up to inverse squaring from the [same construction](https://github.com/eliottcassidy2000/math/blob/f246b0757047bda63341dc02cd7776785b2cdf4d/research/path-mirror-phase-bits-versus-boolean-degree.md#construction). Divide exactly kD disagreement coordinates into k disjoint D-bit blocks and use one degree-D finite-field phase on each block. Its phase changes by OR of its block, independently of x. Thus all nonzero d with at least one marked coordinate are fully resolved; the sole failures form an unmarked (q−kD)-dimensional linear subspace with the origin removed. At q=2, the four-vertex XOR picture distinguishes all four occupancy states, and the degree-two OR makes all three moving disagreements visible.

For any fixed set of e erased bits the same argument applies with k−e: at least max(0,2^max(0,q−(k−e)D)−1) nonzero disagreements alias even on the specified pair. This last bound is an impossibility statement, not an assertion of simultaneous optimal recovery for every erasure pattern. The same count is valid for a boundary code with an anchored F₂^q affine family of paired addresses and degree-D phase tests on that family. It does not assert that the true prime-gap tape visits those addresses.
