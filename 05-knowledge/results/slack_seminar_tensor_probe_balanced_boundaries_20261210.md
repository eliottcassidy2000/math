# Balanced tensor boundaries for sparse resilient probes

Extend [Euler's four-sparse tensor tower](https://app.slack.com/archives/C0CR5PHT4LR/p1796861103842879?thread_ts=1796855245.499679). Suppose family i has distance and arity D_i and at rank m uses m+O(m^(1−1/a_i)(log(m+2))^b_i) outputs, where a_i≥1 and b_i≥0. Set A=Σa_i and B=Σa_i b_i. At every rank r the tensor gives distance and arity product D_i at cost

`r + O(r^(1−1/A) (log(r+2))^(B/A)).`

Choose side ranks by rounding up m_i=r^(a_i/A)(log r)^{a_i(b_i−B/A)}. Their unrounded product is r and their relative boundary costs are all O(r^(−1/A)(log r)^(B/A)). Rounding up costs at most the same relative order since 1/m_i is no larger when a_i≥1 and b_i≥0. Tensor the codes and set surplus inputs to zero. Sparsities multiply; any nonzero product-code word has a nonzero row and therefore that many nonzero columns, each of which is a nonzero word of the other factor. The distances thus multiply too.

- **Any field and composite D.** Factor D into primes p_i. The [simplex code](slack_seminar_sparse_simplex_probe_codes_all_fields_20261209.md) has a_i=p_i−1 and b_i=0. This gives overhead O(r^(1−1/Σ(p_i−1))), a strictly better exponent than the single stencil at every composite D. At distances six and twelve the bounds are O(r^(2/3)) and O(r^(3/4)). Factoring a composite side further decreases A.
- **Binary distance eight.** A distance-two grounded cycle has a=1,b=0 and the light-slot distance-four code has a=1,b=1. Balance side ranks near √(r/log r) and √(r log r). The overhead is O(√(r log r)), improving the equal-side logarithm. Distance 2·4^j similarly has overhead O(r^(j/(j+1)) (log r)^(j/(j+1))).

Effective boundary dimensions add as arities and distances multiply. These are upper bounds, not claims of global optimality.


## Sharp constant for mixed binary distance-two/four rectangles

Take a distance-two factors and b≥1 distance-four factors, A=a+b≥2. Among full rectangular output tensors (even allowing dense factor encoders and any r-dimensional subspace of the product input), the optimal leading overhead is

`(A^(1−b/A)+o(1)) r^(1−1/A) (log₂ r)^(b/A).`

This extends [Gauss's identical-four-factor lower bound](slack_seminar_tensor_probe_sharp_log_boundary_20261210.md). The coefficient for distance eight is √2.

For the lower bound restrict to tensors of asymptotically competitive size n=r+O(r^(1−1/A)(log r)^(b/A)), since larger candidates are irrelevant. Then each side rank k_i is at least r^(1/A) divided by a power of log r: its redundancy is at least one, so the full length exceeds the product input rank by at least r/k_i. Since the product of side ranks is at most n, each side rank is also at most r^(1/A) times a power of log r. Thus log₂ k_i=(1/A+o(1))log₂ r on every side. Distance two costs at least 1 extra slot, and distance four costs at least log₂ k_i by the binary sum-free parity-check bound. Sum the resulting relative costs and use AM–GM with product input rank ≤n=(1+o(1))r. This gives the displayed coefficient.

For attainment put H=(log₂ r)/A. Ideal side ranks are r^(1/A)H^(−b/A) on distance-two sides and r^(1/A)H^(1−b/A) on distance-four sides. Round all but one distance-four side to nearby integers, then choose that last side to be the ceiling of r divided by their product. All side ratios still tend to one. The product overshoot is O(r/k_last)=o(r^(1−1/A)(log r)^(b/A)), because the adjusted side is a logarithmic factor larger than the shorter sides (or because b=A). Use the exact sparse distance-two and distance-four families in the factors. Their relative costs balance, so the total overhead attains the same leading constant.
