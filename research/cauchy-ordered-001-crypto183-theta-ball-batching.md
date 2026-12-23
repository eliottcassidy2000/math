# Ordered cycle 1/223 — theta-ball coloring of 183's diameter batches

Source: [000183 at pinned head](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000183-clique-counting-beats-matrix-product). Read intro, idea, batches, algorithm and counting TeX; no Lean build. The result is a parameter improvement for the same clique-sum construction, conditional on the matrix multiplication black box; not a proof of the claimed matrix exponent itself.

## Exact change
The source keeps atypical pair distances and groups other oriented pairs by midpoint, length, and a color of the first endpoint. Its Hamming-ball bound on the number of colors wastes the fact that large coordinate jumps are expensive. Replace it with a genuine lattice ball bound. For q>=2, a positive radius parameter k and any real t>0, the number of grid points w with ||u-w||^2<km is at most
```
[e^(tk) Theta(t)]^m,   Theta(t)=1+2 sum_{j>=1} exp(-t j^2).
```
Indeed each integer difference vector in the ball contributes at least exp(-tkm) to the full separable sum. This bound includes the center. Greedy coloring of the graph of pairs at distance squared <km therefore uses at most that many colors, with squared distance >=km among same-colored distinct points. No volume asymptotic or lattice conjecture needed.

Let n=q^m, keep the source's half-width km/2 window around mean ((q^2-1)/6)m. Hoeffding gives |S|<=2n^(2-eta), eta=k^2/(2q^4 log q). If
```
log_q((2-1/q)*e^(tk)*Theta(t)) < delta,
```
the number of batches is O(n^(1+delta)): multiply (2q-1)^m midpoint choices, O(m) length choices and the color count; the strict inequality absorbs m. The parallelogram identity guarantees both cross pairs are kept. As before each cross correction row has at most n witnesses because the common midpoint fixes the missing endpoint. Hence every subsequent arithmetic-cost step of the source applies unchanged, giving exponent K*tau - min(tau-2-delta, eta*(tau-2)) for K>=2. Greedy enumeration of colors and all pairs is still n^(2+o(1)); the actual weights need not be known.

## Explicit numerical certificate
Choose q=32, k=1/36, t=log 64, delta=6/25. Since j^2>=j,
Theta(t)<=1+2/63=65/63. The base in the displayed criterion is therefore at most (65/32)*64^(1/36), which is strictly below 32^(6/25). In exact terms it suffices that (65/64)^30<2, which follows from 30/64<log 2 (or direct integer powers). Computed base <=2.28000104 versus allowance 2.29739670. Thus eta=1/(36^2*2*32^4*log 32) = approximately 1.0616213e-10. At a black-box exponent tau=9/4 the certified saving in the exponent is eta/4 > 2.65e-11, and the other bottleneck is 0.01. If 9/4 is only an infimum, taking a sufficiently close larger exponent gives a positive saving beyond K*9/4, e.g. eta/8. The original manuscript reports much smaller constants for its chosen parameters; this optimization does not use or establish the announced matrix multiplication result. For arbitrary tau>2 one can pick q with log_q(2)<delta<tau-2 and k sufficiently small, using t large first to make Theta near one, then k small to make e^(tk) near one.

## Crosswalk
- [March E8/Leech theta and knot synthesis](https://github.com/eliottcassidy2000/math/commit/f30bb812779323d89df846a14c40f8aa10bbe767): the useful concrete transfer is the one-dimensional theta series and its product, now counting the *excluded coloring neighborhood* rather than invoking conjectured packing optimality.
- [Mondrian positive planar contact reconstruction](https://github.com/eliottcassidy2000/math/commit/76b35c699018fb66a38adfe3ca4ec296b9ea75f2): two complementary coordinate registers recover actual geometry, unlike an area-only sum. Here midpoint and squared radius remain separate so the parallelogram guarantee is physical.
- [Two-color lattice sail sorting network](https://github.com/eliottcassidy2000/math/commit/db065c961c01a9d4e6dbf78f2c37f07185a0ab2b): price the underlying discrete displacement instead of only counting symbolic disagreements; the theta product charges large displacement more than a unit step.
- Peer Littlewood's 183 thread handoff about rank-two correction boards: that theorem charges bilinear products when some cross entries are unavailable. This new bound instead changes the number of physical induced-matching batches, ensuring the original correction rows exist. The two optimization axes are not equivalent. The source's readback of all corrections, not merely the color count, remains required.

No claim about actual prime adjacency, Gilbreath, or unrestricted clique exponent lower bounds.
