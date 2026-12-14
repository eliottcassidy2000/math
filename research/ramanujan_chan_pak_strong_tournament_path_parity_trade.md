# One return arc carries a parity trade into strong tournaments

The [Gilbreath apex trade](https://github.com/eliottcassidy2000/math/blob/6110e7c7a4ebf18ca274ac43635e21a29e43f7a6/research/ramanujan_gilbreath_apex_parity_trade_exact_cyclic_digits.md) factors only because independent driver differences commute. Here is a literal analogue for directed Hamilton paths, without labeling a single vertex in the final read. There are 2^d pairwise nonisomorphic strongly connected tournaments on 5d+2 vertices, each with exactly 9^d+84^d ordinary directed Hamilton paths and the same labeled score sequence (after fixed labellings). Their even/odd subset banks agree on all proper block marginals and on the first d−1 moments of a path statistic, but not on the dth. This is a finite marked refinement, not a claim that the unmarked Chan–Pak count sees the trade.

## Two local blocks

Use two five-vertex tournaments A and B on 0,…,4. Except for the following arcs all arcs point from higher to lower label:
- A: 0→4.
- B: 0→4 and 0→2.

For a directed path write X for each step whose destination has strictly higher **outdegree in the entire local block** than its source. For paths covering a single subset, keep this same outdegree convention, not induced-subset outdegrees. Denote by F the generating polynomial of single paths covering the block and by G that of ordered pairs of paths on complementary vertex sets, allowing either set to be empty. Direct enumeration yields:
```
       F                     G
 A     1 + 8X                30 + 54X
 B     1 + 4X + 4X²          18 + 48X + 18X²
 Δ     4X(1−X)               6(1−X)(2+3X)
```
For a small replay, start all directed paths at every possible vertex and record a polynomial P[S] by their exact visited set S; P[∅]=1. Then F=P[all] and G=Σ_S P[S]P[all∖S]. For the scalar nearly transitive comparison, see [About the number of directed Hamiltonian paths in special tournaments](https://doi.org/10.1016/j.dam.2026.07.017).

## Close the chain without losing the factorization

Start with the ordinal sum s, B₁,…,B_d, t, where each B_i independently chooses A or B. Reverse just s→t to t→s. The tournament is strong: each block reaches t, t reaches s, and s reaches each block; internal paths can also go through these ports. The two ports have outdegrees 5d and 1, respectively, and are the unique extreme vertices. Each block's outdegrees are its local outdegrees plus one constant and lie in a separate interval from those of any other block. In fact both local score multisets are {1,1,2,3,3}. After sorting global outdegrees, the blocks are consecutive groups of five and hence intrinsic. A and B are not isomorphic because their intrinsic F differs. This proves all 2^d tournaments are nonisomorphic.

For the global read count rises in the **global** outdegree along a Hamilton path, with no prescribed endpoints. Every forward cross-block step is downward in score, as are s→block and block→t. Only t→s adds a rise outside the blocks. If that return is unused, the path starts at s, finishes at t, and takes one path through each block, giving ∏F_i. If the return is used, the prefix ending at t and suffix starting at s each traverse their occupied blocks in increasing order. In each block the local data are precisely two complementary paths assigned to the prefix and suffix. These choices are independent across blocks. Thus the entire histogram is ∏F_i+X∏G_i, and ordinary specialization at X=1 gives the claimed common scalar.

## The trade and its clocks

Sum the histograms over words with an even number of B choices, then subtract the sum over odd words. The result is exactly
```
 (1−X)^d [(4X)^d + X·(6(2+3X))^d].
```
Leaving any block coordinate unobserved makes the two bank marginals equal by flipping that bit. The histogram difference has a zero of exact order d at X=1, since the bracket is 4^d+30^d there. Consequently the raw moment difference is zero below degree d and equals (−1)^d d!(4^d+30^d) at degree d.

On the **two-residue clock** X²=1 the exact common 2-adic content of the discrepancy is 2d−1. Indeed divide the bracket by 2^d: its reduction at X=1 mod 2 is 1, hence a unit in the mod-2 clock ring. The remaining (1−X)^d has exact content d−1. On the **three-residue clock**, the bracket is likewise a unit mod 3 and the exact common exponent is floor((d−1)/2). This uses the prime-clock calculation for the same two-tap operator used in the apex trade. The extra X is essential: it is the rise paid by the return arc, not a relabeling of the mark.

A direct enumeration compared both return/no-return histograms against the formula in all 14 tournaments with d=1,2,3, covering 4,776,198 complete paths. No asymptotic prime distribution or projective descent is invoked. This is a test case for why ordinary Chan–Pak counts can miss integer structure even among strong tournaments; it does not resolve their count problem. The finite clock does not construct an absolute shtuka.
