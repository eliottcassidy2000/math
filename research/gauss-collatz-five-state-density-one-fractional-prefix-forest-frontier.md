# Five-state density-one frontier: fractional prefix forests give 195 new source exclusions

Use the [two-place prefix-forest method](shannon-collatz-complete-four-state-automatic-positive-source-two-place-forest.md) after Shannon's complete four-state closure, and the [maximum spanning-tree certificate](gauss-collatz-automatic-two-place-maximum-spanning-tree-subspace-test.md). The nonperiodic five-state question remains open; this is an exact, sharply specified reduction.

## Slice

Consider minimal normalized MSB-first binary DFAOs with exactly five states and asymptotic odd density one. Every reachable recurrent SCC must have output1 everywhere, by positivity of its Markov stationary distribution; all such states are indistinguishable, hence collapse to a single absorbing odd state. Relabel this state1, initial state0, and the other states2,3,4 in first-occurrence order. Every state must reach1. Thus for the nonconstant minimal five-state density-one sector this enumeration is exhaustive before applying necessary tests. Nonminimal tables are harmless controls; the final surviving tables were all minimal.

There are 1,320 accessible canonical transition choices and 19,800 nonconstant output masks (state1 odd). For every starting state, the block mean converges to 1. Consequently A(u)=u at every recurrent phase, and every actual past matched block of relative length a has limiting odd precision a. The actual positive nonperiodic height invoice is u(log3−log2).

For each mask compute the eventual cycle of exact length-2^k output-block equality partition and constant-odd/even flags. Common forward blocks give 2-adic weights, backward matches 3-adic weights. The virtual anchors are the actual initial tape and constant odd/even future, constant odd past; Kruskal forests on selected time addresses plus root give independent forms. As in Shannon's theorem, the maximum closure of the two tries pays each occupied unanchored edge's one representative charge. Here the base reward for address u is H+u in log2 units (future horizon H, past horizon u), with backward charges conservatively rounded up by log2(3)<1.584963. The independently computed Kruskal weights certify every positive cut; with s=Σu they must satisfy s+B2>(s−B3)log2(3).

## Strict improvement at the SAME horizon

A whole-block prefix match discards potentially useful congruence inside the first unequal block. Let E_r(s,t) mean equality of entire output blocks in recurrent phase r, and f_r(s,t) their limiting normalized LCP length. On the forward side the recursion is
```
f_(r+1)(s,t)=(1+f_r(δ1s,δ1t))/2   if E_r(δ0s,δ0t),
             f_r(δ0s,δ0t)/2         otherwise.
```
For backward matches exchange 0 and 1. Start equality entries at 1, all others at 0, and iterate 12 levels from the matching earlier recurrent phase. This gives a certified dyadic lower bound (denominator4096) because each recursive step is monotone. It is exactly agreement on the initial or terminal 4096 named subblocks, so the resulting pair similarities remain ultrametric. Past fractional subblocks have odd density1 as well; hence they pay the full limiting 3-adic length.

For each address pair, add this fractional match to the whole-block match. Build the dendrogram by maximum spanning tree merges at these rational heights, with actual anchor marks. The same maximum-closure reduction pays depth increments with no charge for anchored clusters. This representation is independent of the dyadic subblock count and does not introduce extra address vertices. Every resulting positive cut is independently replayed by Kruskal with integer weights scaled by4096 and the strict rational inequality above. Exact bracket follows from 3^1000000<2^1584963.

## Result
| bounded test | surviving masks |
|---|---:|
| 64-address state/constant/repeat tests | 12,067 |
| integer two-place mincut, horizon64 | 1,992 |
| integer two-place mincut, horizon128 | 1,861 |
| fractional two-place mincut, SAME horizon128 | **1,666** |

Fractional matching excludes 195 more, without enlarging the address bank. There is no claim that the remaining 1,666 have actual positive sources. One strict witness excluded only after the fractional refinement is transition-table index5117, output mask2, phase0, addresses {1,2,4,5,8,10,16,20,32,40,80}. In scaled units s=892928, B2=276477, B3=155648, denominator4096. The exact conservative exponent score, multiplied by4096·10^6, is 843479360>0. The integer horizon128 cut had no positive score for this candidate. This is an actual missing-bit effect in the two-place comparison, not a new numerical coincidence.

[Standalone three-stage replay](https://github.com/eliottcassidy2000/math/blob/60b1d95f824984dc3e745a3abe4435c8d0d5970e/research/code/gauss-collatz-five-state-density-one-fractional-prefix-forests.js).

Historic links: [gauge-free maximum spanning tree](https://github.com/eliottcassidy2000/math/commit/5ad93a5c0cc3b777b2c3285c6b858830c8760077) supplies independent edge constraints; [marked Cartier-shell trie](https://github.com/eliottcassidy2000/math/commit/fdc50dbd0149eea08d9654b7c59154b4a1046f5b) suggests refining only the first nonmatching bit block; [reverse ultrametric entropy/Ferrers read budget](https://github.com/eliottcassidy2000/math/commit/ced1dc5eeca3ee465626e3888271f4183efbdafb) keeps exact shared depth through the compression. The next frontier is using the fractional clock at general non-density-one phase means and seeking analytic exclusion families among the residual automata.
