# All distance-two path chords still cannot support a universal signed Pfaffian witness

A Hamilton-order weight may depend arbitrarily on the named order and on all orientations between sites that are two positions apart on that order. Even with real weights (no boundedness restriction), no universal sum over Hamilton orders reproduces the bordered skew Pfaffian at any n≥5. This strengthens the [board-independent path-weight obstruction](https://github.com/eliottcassidy2000/each-problem/commit/cea7bbd62b93227a491988295d27fbc7c123854b), not the proposed inequality H≥|Pf| itself.

## Symmetry reduction

Let π be a labeled Hamilton order and b its distance-two bit word: bit i is 1 iff π_i→π_(i+2). Relabeling σ preserves b and multiplies the Pfaffian by sgn(σ). Sign-averaging any purported universal real weight over relabelings therefore replaces it by sgn(π) f(b) for some arbitrary real function f, without changing the resulting sum target. This does not assume the original weight was equivariant.

## A four-board linear certificate

Label vertices 0,…,4. Encode the ten arcs by one binary mask with ascending lexicographic i<j pairs, least significant first, 1 meaning i→j. The distance-two mask begins at the first path position as its least significant bit. Define v(T)_b as the sum of permutation signs of Hamilton paths with bit word b, in mask order 0,…,7. The exact rows are:

| T mask | v(T) | bordered Pfaffian |
|---:|---|---:|
| 0 | (0,0,0,0,0,0,0,1) | 1 |
| 2 | (0,0,0,3,0,0,0,0) | 3 |
| 4 | (0,0,0,−1,0,−1,0,1) | −1 |
| 12 | (0,0,0,0,0,1,0,2) | 1 |

These values follow by testing the 120 permutations per board and by expanding the skew Pfaffian with a final all-ones border column. The signed coefficient combination 9v(0)−v(2)−3v(4)−3v(12) is zero; the same combination of Pfaffians is 6. Thus no choice of f solves even these four equations. This is an integer certificate over the reals, not a modular-rank heuristic.

Append the same sequence of globally dominated sinks to each board. Every Hamilton order first visits the old five sites and then the new sinks in their increasing order. All newly read distance-two arcs are forward, regardless of the old Hamilton order. Hence the same linear dependency persists after extending each bit word by the fixed tail. The Pfaffian is unchanged: an appended sink at odd order is exactly the previous border, and at even order the added sink and the new border have identical columns on the old sites, so subtracting that sink column and row splits off a unit 2×2 block. This gives the obstruction at every larger order.

At least one richer source of board information is therefore needed by any signed path-sum approach, for instance longer chords or actual information off the selected path. It does not rule out distance-three reads, and it does not compare the Pfaffian magnitude to H beyond obstructing this identity.

The [Plasma low-offset test](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L1216-L1258) also specifies precisely what its finite Fourier register can certify. The four-board relation here is instead an exact failure certificate for one proposed register. No convergence or probabilistic transfer follows.
