# Pairwise-coprime tensor trace sidecars have an exact Latin erasure law

Circular pass 71, directory 000010. Cryptographic framework methods excluded; independent arithmetic tensor gluing extending the two-axis balanced trace repair.

Take a d-axis zero-line-sum integer array with axis sizes n_i>=2. Its integral free coordinates are the box a_i=n_i-1 in each direction, using the last coordinate on every axis to enforce zero sums. The trace Gram on these coordinates is G=tensor_i(I_(a_i)+J_(a_i)). Suppose the n_i are pairwise coprime. We retain the full Gram output Gx modulo any modulus, and may append values at selected actual free-coordinate cells. The same named sidecar must work simultaneously at every prime power and survive any t announced erased sidecar cells, with the Gram output still trusted.

**Exact theorem.** Put a=min_i a_i and P=prod_i a_i. Such a sidecar exists iff t<a, and its minimum size is
```
(t+1) P/a.
```
Proof: at each bad prime p exactly one axis n_i is divisible by p. All other Gram factors are invertible mod p; the kernel of the affected factor is its all-one line. Hence the entire hidden space consists of arbitrary arrays constant along the affected axis. To reconstruct after t erasures, each physical fiber along EACH axis must contain at least t+1 marked cells (every n_i has a prime divisor). Conversely this condition kills each mod-p kernel even after any t erasures, and by successive division of killed inputs by p it also kills the kernel modulo p^k for every k. CRT gives all moduli. There are P/a fibers on a smallest axis, forcing the lower bound; if t>=a such a fiber cannot hold enough distinct cells.

For the construction reorder so a_1=a, number coordinates from zero and choose exactly those cells satisfying
```
x_1 ≡ x_2+...+x_d+r (mod a),   r=0,...,t.
```
For each fixed tuple of other coordinates this gives t+1 distinct marks. For any other axis i, fix all coordinates except x_i. Each residue of x_i modulo a occurs because a_i>=a. The t+1 possible r give distinct residue classes for x_i and hence at least t+1 distinct cells in that fiber. Thus every axis has the needed named multiplicity, and the total is precisely (t+1)P/a. QED.

For n=(3,5,7) the hidden moduli are disjoint; free box 2×4×6 has 48 cells, only 24 are needed for a universal sidecar and one erasure forces 48. For n=(4,5,7), box 3×4×6 gives 24,48,72 for t=0,1,2, with t>=3 impossible. The bounds are physical names, not abstract linear combinations at each prime.

If some prime divides several axes, the simple fiber-hitting criterion is no longer sufficient: its hidden subspace is the sum of arrays constant along any one of those axes. On a two-axis shared prime this is additive row+column potentials and demands a connected bipartite support, as proved in the earlier two-axis sidecar. Pairwise coprimality permits the Latin construction exactly because each individual prime loses ONLY one axis. Do not silently combine all prime defects into one larger common-prime nullspace.

Archive: addressed Pascal quotient of tensor trades (addressed histograms), affine simplex product repair and parity (same product, hidden mixed cut), crossed-anchor grounded rook products (reroute physical constraints). This is a concrete finite all-prime comparison design; it does not supply a global height/product constraint or an absolute shtuka.
