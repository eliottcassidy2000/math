# Gap-weighted decoding of the eta-square Gilbreath row

The [endpoint decoder](https://github.com/eliottcassidy2000/math/blob/23b8cbe635ed8cabdc7347ceb5e92bb0fe7efb52/research/gilbreath-eta-square-transform-integer-decoder.md) uses a uniform quadratic approximation on a span R. The following sharper bound ignores uniform pointwise error and starts directly at the first difference row. It also uses the even lattice of an all-odd prime block.

Write x_0<⋯<x_t for the supporting input of a single depth-t cell, t≥1. Set g_i=x_(i+1)−x_i, endpoints P=x_0 and P+R=x_t. Let Q(x)=(x²−1)/24 and T be adjacent absolute differences; indices i below run from 0 through t−1. For any positive scale mark S, the exact first-row signed error is
```
24 TQ(x)_i − S Tx_i = g_i (x_i+x_(i+1)−S).
```
The two-input absolute-difference map is Lipschitz by the sum of the two local errors. Recursing only t−1 times and using Pascal addition gives
```
|24 T^t Q(x) − S T^t x|
 ≤ Σ_i binom(t−1,i) g_i |x_i+x_(i+1)−S|.
```
If the pair sums are available, their weighted median with weights binom(t−1,i)g_i minimizes the right side. This is a bound on the decoder error, not an assertion that every combination of signs is reachable.

With only the support endpoints, take S=2P+R. The effective midpoint x_i+x_(i+1) lies between 2P+g_i and 2P+2R−g_i. If g_i≤G≤R, the bound is therefore at most
```
2^(t−1) H(R−H),    H=min(G,R/2).
```
The estimate works with any valid stated gap cap G≤R, or replace a larger one by R. In the uniform small-gap regime G≪R this improves the R² estimate by a factor of order R/G. All x_i odd implies T^t x even, so round 24 T^t Q(x)/S to the nearest **even integer**, not the nearest integer. The sufficient strict inequality is S>2^(t−1)H(R−H). Parity of the *half*-gap output is not supplied by this observation; it follows only after exact decoding.

For an all-odd prime block in [X,2X] of t+1 consecutive primes and a Cramér-scale cap G≤C log²X, its local span is at most tG; thus the sufficient error bound grows at most as 2^(t−1)t C² log⁴X. In particular all such cones decode for t≤log₂ X−5 log₂ log X−K with a sufficient absolute K depending on C. This is a conditional decoder for finite cones. It does not include the prime-2 wall, derive a gap cap, or give a bound on how long parity runs last after decoding.
