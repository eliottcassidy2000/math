# A shortest-path oracle for the full signed comparison certificate

The [all-order valuation bands](https://github.com/eliottcassidy2000/abstract-structures/blob/9ffeef1ab8b7e749429bc2c4c9d81675f3f931ed/cards/marked-ray-escape/gilbreath-all-order-valuation-band-certificates.md) give explicit sufficient banks. One can also test an arbitrary proposed bank at all orders without listing the interaction monomials. The same oracle separates the fractional certificate LP from violating sign chains.

Fix a supplied strict sign board (a frozen reference suffices), a set of programmable gate coordinates, and even source vectors. Write p(g) for the valuation of the **signed** prefix from the target to just before g, q(g,h) for that of the signed bridge excluding its endpoints, and s(g) for the minimum signed suffix valuation over all half-source outputs. Exact zero is valuation infinity. All transports are evaluated at the supplied board, including the pinned gates. Changing a chosen comparison from its baseline sign multiplies its path factor change by an odd unit times 2.

For a chain g_1<…<g_d, the coefficient valuation of the corresponding flip product is exactly
```
2+p(g_1) + Σ_(i<d) [1+q(g_i,g_(i+1))] + s(g_d).
```
This is the path product with a factor two from the even sources and a factor two for each flip. No sum over chains is taken within a coefficient: after choosing the marked gates, the intervening path sums are independent segment transfers. A multivariate polynomial on the Boolean cube has unique squarefree coefficients over Z/2^m; hence its restriction is constant iff all surviving nonempty coefficients vanish.

## Validate an integral bank and separate the fractional relaxation

Delete the gates already selected in an integral bank. Make a directed acyclic graph on the remaining gates. Start at g with cost 2+p(g), traverse g→h at cost 1+q(g,h), finish at g with cost s(g). A shortest path has total cost less than m exactly when the bank fails to fix the answer mod 2^m. The path supplies the missing mixed comparison support. This needs O(n²) arithmetic after the signed transfers are tabulated, for n eligible coordinates. A support is a witness of nonconstancy; the single all-flips evaluation on that support need not itself be the differing output when lower coefficients also occur.

For fractional read weights x_g∈[0,1], the exact relaxation requires Σ_(g∈chain) x_g≥1 for each chain of valuation below m. Use the same graph lifted to states (g,v), with accumulated valuation v<m. Each start charges x_g and each traversal into h charges x_h; finish when v+s(g)<m. The minimum weight of a finishing path is the minimum left side of all the constraints. This gives a separation oracle using O(m n²) arithmetic and O(m n) states, plus the cost of the signed transfer table. The dual packs valuation-budgeted chains against vertex capacities. This does not make the integral minimum a single flow in general: one physical sign can be visited at different valuation levels in different paths, but paying for its read buys every copy.

## The first visible digit of *every* eligible mark

On the same graph, let f(g) be the smallest cost to arrive at g from a start (including its own flip) and b(g) the cheapest remaining cost through a finish. One forward and one backward DAG pass show that the first modulus noticing g is 2^(f(g)+b(g)+1), unless the through-cost is infinite. This works with arbitrary thinning, pinning, and multiple source outputs; no one-turn availability assumption is needed. In the all-layer single-source case it recovers the local minimum in the [Pascal-turn visibility theorem](https://github.com/eliottcassidy2000/math/blob/223336c39ccc3cfa7e640de3268141a95d4615b2/research/fermat_gilbreath_cubic_only_gate_sharp_depth_actual_primes_20261214.md).

Finite audit: 144 supplied boards at depths 1–4 with signed sources and one or two simultaneous outputs. Reconstructed the full flip polynomial by integer Möbius differences. Compared minimum witness weight at nine precisions (1,296 tests, 1,065 violated candidate banks in the chosen scaling), and every mark's through-cost against the enumerated minimum coefficient valuation. This is a finite certificate oracle, not a source of programmable signs on an actual prime tape or a proof at the prime-2 wall.
