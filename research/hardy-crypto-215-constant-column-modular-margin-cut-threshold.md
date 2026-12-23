# Sharp modular margin and directed-cut threshold with a constant column shore

Cyclic 27/223 · 000215. Read [electrical-network orientation paper](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks/tex/intervals.tex), introduction/idea, intervals, rounding, odd-cut splitting, sharpness. This is an exact rectangular special case of [Neményi's canonical margin solver](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/nemenyi-crypto-215-bipartite-margin-exact-residue-cut-solver.md), not an all-residue balanced threshold.

Let K_(a,b), with a≥2,b≥1, be oriented by a 0/1 matrix from the a-shore to the b-shore. Require each column sum equal d, 0≤d≤a, and prescribe row residues r_i mod m≥2 with Σr_i≡bd. Ask for every nontrivial directed cut to have at least λ outgoing arcs (λ a nonnegative integer). Then every compatible row residue vector permits such an orientation iff
```
λ≤min(d,a−d),
b−2λ≥m−1,
b min(d,a−d)−aλ≥(a−1)(m−1).
```
In particular when a<m, a column RESIDUE d is the same as exact d, so the theorem covers the true one-constant-shore modular setting. Strong connectivity corresponds to λ=1. The threshold is sharp and holds for arbitrary moduli, including even ones.

Proof of exact cut formula: for any realized row margins x_i and constant columns d, the cut with row subset U and column subset W, k=|U|,l=|W|, has outgoing count Σ_U x_i+l(a−k−d). For 0<k<a the minimum over l is at 0 or b, yielding Σ_U x_i or Σ_(A\U)(b−x_i). For k=0,a nontriviality leaves at least one column or its complement, forcing a−d and d respectively. Thus the global minimum cut is exactly min(d,a−d,min_i x_i,min_i(b−x_i)), and every realization has the same minimum. The formula also holds when a or b is small enough that certain classes are absent, because the singleton cuts attain the displayed terms.

Any integer row vector 0≤x_i≤b summing to bd is realizable with constant columns: the bipartite margin criterion is Σ of k largest rows ≤Σ_j min(d,k)=b min(d,k), immediate from row bounds and total. Alternatively fill a cyclic list of b columns with consecutive row blocks of lengths x_i: each row uses each column at most once and total bd covers each column d times.

Hence require x_i∈[λ,b−λ]. Shift to z_i=x_i−λ, capacity B=b−2λ, total T=bd−aλ. For λ≤min(d,a−d), all T and complements are nonnegative. If B<m−1, a residue is missing in the interval; select it in one coordinate and use a second residue to match T mod m, so universality fails. If B≥m−1, each coordinate has allowable lifts forming an arithmetic progression step m, so attainable totals are exactly the congruent integers between sums of their minimum and maximum lifts. The greatest possible sum of minima within the required congruence class is the largest integer ≤a(m−1) congruent T mod m, since every sum in [0,a(m−1)] occurs with digits 0..m−1. For T≥0 it is ≤T iff T≥a(m−1)−m+1=(a−1)(m−1). Complementing z coordinates gives the identical requirement aB−T≥(a−1)(m−1) for sum of maxima. Combining proves all three conditions. This also produces explicit failure residues whenever the criterion fails.

For instance m=5,a=4,d=2, ordinary universal rows begin at b=6; strong begin at b=8, two-directed-cut reserve at b=10. For m=3,a=2,d=1, ordinary begins b=2; strong b=4. This separates column degree and row capacity in the 3→5 transition.

Verification: 1,372 parameter charts and 13,986 compatible residue multisets checked against individual lift intervals; 2,500 actual constant-column binary boards (a,b≤4) checked against all directed cuts; all agree. No Lean build.

Three roots:
- [Bipartite deletion margin for Erdős 65](https://github.com/eliottcassidy2000/math/commit/a2e1b26dd6455543a9198f7ac25fd02be4d82bc1): exact margins and cycle carriers are distinct.
- [S50 bipartite LRC parity and apex](https://github.com/eliottcassidy2000/math/commit/530ab82208831a28a5d986f333ba98510893e653): named opposite shores retain separate information.
- [Landau score-polytope merger](https://github.com/eliottcassidy2000/math/commit/6dffffd5a4b8b9c75a34762c273d94053e8de721): the common total is the sole remaining constraint when one shore is exactly uniform.

This complements Shannon's dense ordinary/strong score-fiber asymptotics and Hadamard's sparse cactus maximal fibers. Here the minimum directed cut can be read from the individual margins alone, even with noncactus supports. The unrestricted balanced K_(2m−2,2m−2) conjecture remains distinct and open in this session.
