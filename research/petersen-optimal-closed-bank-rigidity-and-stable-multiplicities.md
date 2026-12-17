# Which Petersen closed-circuit banks attain the traversal optimum?

The [cost frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/48b751a278f372960079d61bcc5a1da6c8cf07bd/abstract-concepts/petersen-closed-circuit-sharp-all-distances.md) gives the optimal value, and the [twenty-test criterion](https://github.com/eliottcassidy2000/math/blob/46cca2ef694092faa38f651e3b3506474a6b0ba8/research/hardy-petersen-closed-circuit-twenty-test-criterion.md) checks a named bank. Counting multiplicity vectors on the ten pair and five singleton types, with labels kept and read order ignored, gives:

| Distance 8k+r | k=0 | k=1 | k≥2 |
|---|---:|---:|---:|
| r=0 | 1 | 1 | 1 |
| r=1 | 120 | 440 | 560 |
| r=2 | 12 | 112 | 112 |
| r=3 | 20 | 50 | 50 |
| r=4 | 10 | 10 | 10 |
| r=5 | 30 | 50 | 50 |
| r=6 | 10 | 10 | 10 |
| r=7 | 5 | 5 | 5 |

The 120 banks at distance 1 are at cost 24, not the translated cost 22. Stabilization by k=2 means the set of vectors modulo translation by the full block stabilizes. It is not just equality of counts: each translated vector has an exact earliest legal rung.

Let h_ij and o_i be pair and singleton multiplicities, with totals H and O, and D_i=Σ_j h_ij. The two binary families give slacks t_i=D_i+O−o_i−d and s_ij=D_i+D_j−2h_ij+o_i+o_j−d. Put T=Σt_i, S=Σs_ij and S_i=Σ_{j≠i}s_ij. Then

    6H+8O=(25d+3T+S)/2,
    H=(S−T+5d)/4, O=(3T−S+5d)/8,
    4o_i=S_i−t_i−T−2d+4O,
    2h_ij=t_i+t_j+d−2O+2(o_i+o_j)−s_ij.

These identities invert the slack map. At the optimum, 3T+S is bounded by 19 and depends only on r except for d=1. Add 8 to d and the same slack data add 1 to every multiplicity. Enumerate the bounded compositions of T and S at d=r, allowing signed multiplicities; first impose integrality, then find the least k that makes all translated weights nonnegative. Each of the five additional ternary supports contains eleven reports, so its excess over requested distance grows by three per rung. Enforce those five inequalities by raising k if necessary. The [replay](https://github.com/eliottcassidy2000/math/blob/b3fef5f6db1cbfb9128c4f044a6dcc6ca01f9e79/research/verify_petersen_optimal_closed_bank_multiplicities.mjs) checks the complete table by these rules.

## Unique full-block optimum for any odd number of colors

For the [odd-color full-block law](https://github.com/eliottcassidy2000/abstract-structures/blob/a0d1f5c16afca93d694b2164204f4f6caf6c39ee/abstract-concepts/odd-color-closed-circuit-full-block-law.md), attach a distinguished zero color. Singleton and pair multiplicities then form the weighted complete graph on N=n+1 vertices. Equality in either full-block lower bound forces equality on every two-vertex cut, since its two test orbits enter with positive coefficients. If a_i is degree and A the total degree sum, we have 2w_ij=a_i+a_j−d and hence (N−4)a_i=(N−1)d−A. Therefore all weights agree when odd n≥5. The repeated full block is the unique named-type optimum, not merely one sharp construction.

These results are for finite color data; they do not give a prime cancellation estimate.