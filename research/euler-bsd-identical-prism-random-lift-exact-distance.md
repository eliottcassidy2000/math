# Fixed-degree identical prisms attain their spectral optimum with exact cut distance

The [fixed-degree theorem for identical rails](https://github.com/eliottcassidy2000/math/blob/5806f885a8be13bf22521b5ff35d2e1dcfe69086/research/euler-bsd-prism-fixed-degree-spectral-optimality.md) left open whether the lower-degree spectral optimum can retain the exact binary cut distance. The [independent-rails note](https://github.com/eliottcassidy2000/math/blob/ffb1787ba383e7f406ca99008192f43fa594063f/research/bsd-prism-independent-rails-sharp-degree-seven.md) supplies a random-cover argument in a different lift space. Apply it on **one rail before copying** and the missing simultaneous guarantee follows, for every fixed base degree j≥3.

Take a random N-cover G of K_(j,j). By [Bordenave's random-cover theorem](https://arxiv.org/abs/1502.04482), with high probability the new adjacency eigenvalues have absolute value at most 2√(j−1)+o(1). The old nontrivial eigenvalues are zero. Put γ=j−2√(j−1)>0. With high probability λ₂(L_G)≥γ−o(1).

If there is a cut of size <j, let s be the size of its smaller side. The Rayleigh cut bound on this event gives s≤4(j−1)/γ for large N. Simplicity implies s≥j+1, since a side of size ≤j has at least s(j−s+1)≥j edges crossing. The induced graph then has e≥(js−j+1)/2>s. In the random cover, for each fixed small s-vertex graph with e specified edges, the expected number of embeddings is O(N^(s−e)): there are O(N^s) placements in the fixed base fibers, and each possible local matching permutation must realize the corresponding specified disjoint pairs. Inconsistent fiber assignments have probability zero. There are finitely many candidate graphs at these sizes. Thus with high probability no such dense small side exists, and G has edge connectivity exactly j.

Copy that one rail to form G□K₂. A nontrivial cut splitting both rails costs at least 2j; when just one is split it costs at least j+1, counting at least one vertical matching edge. If neither rail is split, a nontrivial cut costs |G| vertical edges. Singletons attain j+1. At the same time the local real gap is min(λ₂(L_G),2). This matches the Alon–Boppana lower bound on amplification and gives **both** optimal asymptotic conditioning and exact cut distance, even at j=3,…,6 where the layer bound is unavailable.

The two models now have comparable sharp formulas at the same total query degree d=j+1:
```
identical rails:   1/sqrt(min(2,d−1−2√(d−2)))
independent rails: 1/sqrt(min(2,d−2√(d−1))).
```
The improvement is strictly positive for d=4,…,7 and disappears once both saturate at d≥8. This comparison concerns an infinite family of local finite measurements, not the global BSD height step.
