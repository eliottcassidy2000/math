# Exact cut-price spectrum with pinned arrows on the two-sheet tournament compiler

Extend [Euler's split-edge budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d912fadd06784960ef10f90c0cb4fa125f2c3951/cards/marked-ray-escape/lucas-quintic-split-budget-spectrum.md) and [Kaczynski's two-sheet compiler](https://github.com/eliottcassidy2000/math/blob/9903d14f4c587ac33d171a362673f93b3ce952e9/research/gilbreath_two_sheet_double_tournament_exact_price_spectrum_20261214.md). Fix the split pairs **by label**, and prescribe common arrows on any subset of the unsplit pairs. For odd seed order t≥5, the same exact physical price formula is
```
L(t²−t)+(L/2)R,   L=2^(t−1),
R=max_i b_i−min_i b_i.
```
The split-pair contributions cancel from the combined imbalance b. The graph G consists of free unsplit pairs, with degrees d_i. The pinned unsplit arrows give imbalance c_i. If x_i is the chosen free outdegree then b_i=c_i+2x_i−d_i.

## Every feasible band has a cut certificate

For a proposed band [A,B] on b, define integer bounds
```
ell_i = max(0,ceil((A−c_i+d_i)/2)),
h_i   = min(d_i,floor((B−c_i+d_i)/2)).
```
Reject immediately if some ell_i>h_i. There is a legal orientation in the band **if and only if**, for every vertex set S,
```
e_G(S) ≤ sum_(i∈S) h_i,
sum_(i∈S) ell_i ≤ e_G(S)+|delta_G(S)|.
```
Here e_G(S) counts internal free edges. Each must contribute one tail in S; a cut edge can contribute at most one. This proves necessity.

For sufficiency, use Hall's theorem to assign one tail per free edge subject just to the upper quotas (vertex i has h_i available slots). For any collection of edges, its total is at most the number of internal edges of its endpoint set, so the first inequality gives Hall. Among such assignments choose one minimizing the total lower-quota shortfall. From a deficient vertex, follow free oriented edges **backwards**. If a reached vertex has outdegree above its own lower quota, reverse the path to transfer one tail from it to the starting vertex, respecting all upper quotas. Otherwise the reached set S has no incoming free edge from its complement, and every reached vertex is at or below its lower quota, with at least one strict deficit. The total outdegree in S is then e_G(S)+|delta_G(S)|, contrary to the second inequality.

The actual assignment is a single standard lower/upper flow: source to each edge-node with demand one, edge-node to either endpoint, vertex to sink with the listed quotas. Thus no exponential subset loop is needed to decide a proposed band. It also gives the **full exact** range spectrum: for each R>0 and each possible A, pin distinct candidate extremizers at A and A+R by replacing their individual quota intervals with the exact integer outdegree dictated by those values (reject an inconsistent pin), then solve the same flow. For R=0 just test the band. All values of b are between −(t−1) and t−1, so this requires only polynomially many calls. No-lock minimum on a fixed retained graph is 0 if it is even-degree and 2 otherwise: balance an Euler orientation after adding a dummy vertex adjacent to the odd-degree vertices, then delete it. The pinned maximum also has a closed form,
```
max R = max_(i != j) (c_i−c_j+d_i+d_j).
```
For a fixed pair orient all free edges out of i and into j; the shared edge, if present, permits both prescriptions and contributes two.

## A scalable obstruction to checking only per-seed degrees

On t=2k+1 seeds (odd k≥3), make two disjoint size-k groups and one extra seed. Make the pairs inside each group free and pin every cross-group pair from the second group into the first. Split all pairs involving the extra seed. At each individual vertex the band [−1,1] is possible, and summing its quotas over all vertices gives exactly the number of free edges. Nevertheless the first group asks for every internal free edge to contribute a tail at **both** endpoints. The cut certificate rejects it.

For every orientation the group mean imbalances are −k and +k, so the minimum attainable range is at least 2k; orienting the two free odd cliques regularly attains it. In the first example k=3, a triangle is either cyclic or transitive, so the complete attainable ranges are 6,8,10. This gives a genuine gap between per-seed feasibility and physical locked-sheet feasibility while leaving the folded alphabet unchanged. It is a finite compiler result, not a prime-wall claim.
