# A one-apex Hamilton read is an exactly constrained binary circuit

Every collection of bits can be placed on marked tournament chords, but one Hamilton apex does **not** compute an arbitrary Boolean function of those bits. There is an exact universal constraint: after subtracting the old Hamilton count, its response is a **positive directed cut on the original tournament**, with an even positive capacity on every pair. This strengthens the [marked endpoint recursion](./kaczynski_marked_apex_metagraph_path_cover_recursion_20261212.md) and makes the Turing-tape analogy testable: an isolated local gate needs cancellation of the other couplings, not just free binary coordinates.

## Directed cut with no unidentified vertex term

Let S be the set of old vertices the new vertex z beats. Let Gamma_uv be the marked ordered two-path count (first path ending at u, second starting at v), and put w_uv=Gamma_uv+Gamma_vu. Then
```
H(T+z)−H(T) = sum_(u→v in T, u∈S, v∉S) w_uv.
```
To see the finite balance, begin with the actual old Hamilton paths. In a contact word along one old path, the allowed places for z are the first position if its first bit is 1, the last if its last bit is 0, and the internal rises 0→1. Their total is one plus the number of falls 1→0. Summing the one per path gives H(T); summing a fall u→v gives Gamma_uv. The extra Hamilton paths not counted this way are those that lose their path property when z is deleted: they use u→z→v where v→u in T. That counts Gamma_uv on the reverse direction of precisely the same cut. Adding the two contributions proves the formula.

In the cut-plus-charge convention, the symmetric capacity can therefore be taken as w_uv/2, and the vertex charge is exactly that capacity's *oriented divergence*. There are not two unrelated free arrays to optimize. Deterministically taking the smaller response subject to any set of pinned yes/no contacts is an ordinary directed min-cut problem with these capacities (pins are infinite-capacity arcs). This does not give a maximum or an arbitrary count selector.

## Every pair interacts, and its capacity is at least two

For any old pair {u,v}, one of the two directions admits a spanning Hamilton order with u,v consecutive, allowing the pair's edge to be oriented in the chosen direction. Here is a direct reason. Take a Hamilton path of the rest, which exists by [Rédei's theorem](https://arxiv.org/abs/2510.10659). If its last vertex beats at least one member of the pair, append the pair beginning there; if either member beats its first vertex, prepend the pair ending there. Otherwise the first vertex beats both, and the last beats neither. Insert the pair at the first gap where the next vertex ceases to beat both: the previous vertex beats both, and one member beats the next, so choose that member last. The empty-rest case is immediate. Cutting the constructed order at the marked pair gives a witness of one of Gamma_uv,Gamma_vu being positive.

The flip formula says their difference is a difference of two odd Hamilton counts, so their sum is even. Thus w_uv≥2, and every mixed Boolean coefficient for two free contacts is ≤−2. More explicitly, writing f for the apex response, for any two masks A,B,
```
f(A)+f(B)−f(A∩B)−f(A∪B)
    = sum_(u∈A\B, v∈B\A) w_uv
    ≥ 2 |A\B| |B\A|.
```
The constant two per pair is sharp, e.g. adjacent positions of a transitive spine have Gamma values one and one. Complementing any input bits only switches signs of the affected quadratic coefficients; it cannot destroy an interaction or change the negative product of the three signs on each contact triangle. Pinning auxiliary contacts cannot remove a live-live interaction either. In particular an exact nearest-neighbor tape cost with a missing pair interaction cannot be represented as a single apex count, even with arbitrary fixed contacts and affine normalization. A second chart or an explicit subtraction is genuinely needed.

## Exact zero-gain gluing choices

Since every capacity is positive, H(T+z)=H(T) iff S has no outgoing old arc to its complement. The strongly connected components of a tournament form a total transitive order; such an S is precisely a terminal union of whole components. Hence if T has c strongly connected components (and at least one vertex), there are exactly c+1 zero-gain masks, each itself fixed by every automorphism. For strong T the only zero-gain choices are source and sink. This is one exact count and arrangement of a marked layer, not a positive-gain coverage claim.

In the symmetrized reading the contribution of a pair is (w_uv/2)(x_u XOR x_v), exactly the binary comparison underlying [the Gilbreath sea boundary](https://github.com/eliottcassidy2000/math/commit/0b08cb6bb155692c0e42825efba6d5d55eb1e0f9). The directed reading adds the incidence placement that the XOR matrix alone does not record. The [original runner tournament analysis](https://github.com/eliottcassidy2000/math/blob/54b0cd18e041a48eaa18c252986e9f89596552b9/00-navigation/SESSION-LOG.md) supplies the phase-comparator idea; [the literal machine constructions](https://github.com/eliottcassidy2000/math/commit/7f6987db0cc31f79d603cfa58488a23d3e5c4b75) supply the local-update comparison; [the Zeckendorf block seam](./kaczynski_zeckendorf_fibonacci_correlation_lucas_seams_20261212.md) supplies an example where a boundary interaction must be computed in a separate marked chart. These are finite constraints on tournament encodings, not a proof of Gilbreath, Lonely Runner, or Chan–Pak.
