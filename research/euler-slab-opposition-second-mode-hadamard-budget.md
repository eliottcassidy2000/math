# Erasing the slab's second mode by choosing the initial opposite pairs

The [all-time two-mode law](biased-slab-uniform-all-time-tv-two-mode-crossover.md) concerns a specified start: passing to opposition erases the odd mode but keeps the degree-two mode. Instead of changing the refresh rule, change the initial law. The exact budget for erasing degree two from an initial mixture of opposite pairs is a tight-frame problem; equality is equivalent to a Hadamard matrix.

Let n=2m≥4. Encode an m-subset and its opposite by balanced spin vectors ±z∈{−1,1}^n, and start with weights w_i>0 on k distinct opposite pairs (sum w_i=1), equally split within each pair. Let P=I−J/n be orthogonal projection onto the zero-sum space.

**Criterion.** The initial law has no Johnson mode of degree two iff

`Σ_i w_i z_i z_i^T = n/(n−1) P`.

Opposition symmetry kills all odd degrees. Off-diagonal spin products are quadratic, and their means under the stationary slice are −1/(n−1), since Σ z_i=0 and all sites are exchangeable. The diagonal is always one. Together with constants and degree-one functions the products span all functions of degree at most two. This proves both directions and the criterion remains valid on the opposition quotient itself. Applying the matching refresh then multiplies each remaining component by its eigenvalue without regenerating the vanished component.

**Size and equality.** Since the matrix on the right has rank n−1, k≥n−1. If k=n−1, the columns √w_i z_i form a square scaled isometry onto the zero-sum space. Thus the z_i are mutually orthogonal and each w_i=1/(n−1). Appending the all-ones vector gives a binary Hadamard matrix of order n. Conversely a normalized Hadamard matrix gives exactly that initial law. For n>2, two other columns of a Hadamard normalized to first column ones split the row patterns (++,+−,−+,−−) into four equal classes. Thus every odd-half-weight slab (n≡2 mod 4, n≥6) requires strictly more than n−1 pairs. At n=4 the three balanced opposition pairs are exactly the three matchings on four names, with orthogonal spin columns; uniform start among them saturates the bound.

**Explicit odd-half-weight small case.** For n=6 and m=3, all ten opposite pairs are necessary, even with continuously variable weights. As in the [signed triangle register](euler-five-cube-slab-petersen-two-graph-and-tower.md), distinct partitions have oriented spin inner product ±2; diagonal squared inner product is 36. If the tight-frame criterion holds, evaluating its quadratic form on each z_j gives 36w_j+4(1−w_j)=36/5, where an absent pair has w_j=0. Hence each of the ten weights is exactly 1/10. This proves that at Petersen size exact second-mode cancellation is possible only by using the full stationary opposition register. By contrast an order-eight Sylvester Hadamard gives seven opposite pairs at n=8, only one fifth of the 35 opposition pairs, while still erasing the full second mode.

This is a marked initial-law theorem for the matching model, not a statement about prime-gap mixing.
