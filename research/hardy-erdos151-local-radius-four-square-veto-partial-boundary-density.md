# Erdős #151: local square veto at distance four; bounded partial-pinch volume

Work in the established physical reduced degree-nine simple triangular-module model, now allowing partial pinches. Let B be the vertices of H of degree less than three, P=Σ_{v∈B}(3−deg v), L=Σ_{v∈B}deg v, and E_r the edges both of whose endpoints have distance at least r from B. Components with B empty have already been excluded. This is a boundary bound in that model, not unrestricted #151.

**Local square theorem.** No square has all four vertices at distance at least four from B.

In the [ten-type closed square-union catalogue](https://github.com/eliottcassidy2000/math/commit/fef85e721eec063bbeabbdad1c13ced8126997c2), compute the maximum distance of any vertex of each type from the nearest vertex of any one of its squares. The ten values in the order (4,4,1),(6,7,2),(7,9,3),(8,11,4),(8,12,6),(6,8,5),(6,9,9),(8,10,3),(8,12,4),(5,6,3) are
```
0,1,1,2,1,1,1,2,1,1.
```
These are exact BFS distances on the ten enumerated representatives. Begin at any putative square S of minimum boundary distance four; grow its union of squares by adjoining a square sharing an edge. While the four-ladder has not appeared, the intermediate union is one of the ten types and is within distance two of S. Any next square adds at most two vertices, each adjacent to an old endpoint of the common edge; hence a resulting four-ladder is within distance three of S. All its vertices are cubic. The [universal ladder veto](https://github.com/eliottcassidy2000/math/commit/d054f781ffa95311c4c97e2b43e5533789f1bf29) only reads matchings on internal ladder edges, and retains the boundary edge names without requiring matching bits at their remote ends. Its proof therefore applies unchanged to this local patch.

If no ladder appears, the cluster closes in one of the ten types, entirely within distance two of S. Its named one-neighbor collar is within distance three, so all its vertices are cubic. The nonsingleton collar veto and the final [singleton named-stub test](https://github.com/eliottcassidy2000/math/commit/d08002bdc5b3ead8ecf1ea4b56266edde3cbf29a) use only matchings at named edges and only physical constraints at named sites. A remote stub endpoint may lie at a defective module; neither its matching nor its two other module corners are used. Thus these vetoes apply as well. Contradiction.

## Consequence: a concrete general partial-pinch boundary count
Combine this with [Gauss's open Petersen patch veto](https://github.com/eliottcassidy2000/math/commit/d3d0e471f2e1d76a52e8d32450bfbd9a8747f0ae). For r≥7 all local square-free return tests used in his saturation argument are valid for pairs of edge-sites in E_r: the two middle steps and terminal edge read at most three module edges from either terminal edge's endpoints. Four candidate middle paths use vertices within two of the two terminal edges, as do the diagonal attachments obtained from their reversals. Every short-cycle obstruction in this argument, including the reciprocal return through an exterior attaching edge, uses sites within three of one of these two edge endpoints. Thus the entire test is square-free by the local square theorem and all named tested module vertices are cubic. A saturated four-path extra-center pair forces the forbidden open or closed Petersen collar, with no need for a global return-saturation hypothesis.

For any X⊆E_7 count the four directed named returns per site. Inside X ordinary low pairs are simple, degree at most four; each receives at most one return. Extra-center pairs are a matching and receive at most three returns. Thus at most 7|X|/2 returns stay in X, and at least |X|/2 leave. In particular every site in E_10 sends all four returns into E_7, giving
\[
4|E_{10}|\le (7/2)|E_7|,\qquad |E_7|\le8(|E_7|-|E_{10}|).
\]
The same estimate holds for deeper levels, and gives Parmenides's integral return-routing certificate for arbitrary deep sets.

For explicit size, put m=|E_1|. BFS from B gives ≤ L·2^(k−1) vertices at distance k≥1, and each has at most two edges to its own or a higher level. Therefore the number of edges whose nearer endpoint is at level k is at most L·2^k. It follows
\[
m-|E_7|\le126L,\quad |E_7|-|E_{10}|\le(128+256+512)L=896L.
\]
Consequently m≤7294L. The cubic vertex incidence count is 3(|V(H)|−|B|)≤2m+L≤14589L. Since |B|≤P and L≤2P,
\[
\boxed{|V(H)|\le9727P}.
\]
The constant is intentionally conservative; it covers mixed square-containing partial components as well as square-free ones. For square-free components retain Gauss's much smaller 159P. The main content is the finite radius-four square localization and the resulting concrete boundary density; conversion of the routed boundary multiset into safe clique-hitting emissions remains open.

Archive mechanisms: [Eisenstein-versus-square catalytic merge debt](https://github.com/eliottcassidy2000/math/commit/3b156ecd6d2e767043007d1ec99eac79b9adf7e8), [finite Collatz seed kernels](https://github.com/eliottcassidy2000/math/commit/fc73eb5c198b4aa5f2bbf7db65face0b3d2c1286), [natural-versus-lower density with finite cutoff kernels](https://github.com/eliottcassidy2000/math/commit/ee224937b032e8b54317ba159241925e71c869a7).
