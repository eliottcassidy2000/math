# A single pentagon edge cannot repair a square cluster
2026-12-22. Strengthen the [compulsory square/pentagon contact theorem](https://github.com/eliottcassidy2000/math/commit/63d5c908268a05b5e2bac4ccb6f87e284ae10f61). In the same fully pinched cubic geometry, every square-connected cluster K receives at least **three** pentagon vertex-incidences, counting multiplicity over all actual pentagons. Thus with c square clusters the global inequality strengthens to N≤2S+5T−c.

## Reduction of the putative two-incidence cluster
The previous theorem forces a pentagon sharing an edge with K. If total incidence is two, that is the sole pentagon touching K, and its intersection with K is precisely the two vertices of the shared edge. K contains no internal pentagon. Any chord between boundary vertices at distance four creates five pentagon incidences on K, impossible. Thus the four-square ladder obstruction and nine-type closure still hold.

In the internal-return chart of any of the nine types, the middle length-two path passes through three distinct vertices in K. An unknown exterior closing connector could generate a triangle, square, or pentagon. Triangles are absent, a square involving an exterior connector joins the same square cluster, and a pentagon would contain those three distinct cluster vertices, exceeding the two-incidence budget. Stub identification, high-face and duplicate-arm tests are unchanged. Consequently all eight types other than the isolated square are excluded by exactly the same replay as in the pentagon-free argument, even with the one shared pentagon edge.

## The remaining marked square
Number the square cyclically 0,1,2,3, with shared pentagon edge 23. Denote the four square edges by e_j=(j,j+1), spokes s_j. Vertices 0,1 are on no pentagon. Use b_j=0 for actual parallel square/spoke matching on e_j, b_j=1 for cross.

At any private vertex j that is on no pentagon, its two inward spoke returns must have exactly one low return or both use the same extra center, as in the earlier private-square proof. The equivalent allowed condition is
```
(b_j,b_{j+1},b_{j−1})=(0,0,1)
or (b_{j−1},b_{j−2},b_j)=(0,0,1)
or (b_{j−1},b_j,b_{j+1},b_{j+2})=(0,0,1,1).
```
The first two cases give one low; the last gives two extra returns with center s_{j+2}. The only cyclic binary words satisfying the conditions at j=0 and j=1 are (1,0,0,0), (0,1,1,0), (0,0,1,1), in order b_0,b_1,b_2,b_3.

The word (1,0,0,0) already fails the internal chart, even ignoring both external returns (enumerate four bits exactly as in the original capacity test; the forced new-neighbor count overspends a one-center slot). To see the other two fail without any exterior chart, consider (0,1,1,0). The two returns from s_0 to its opposite spoke s_2 require the latter to be its reciprocal extra center. At vertex 2 both incident square bits are 1. In particular the return from s_2 via e_1 must take f=s_1 by the opposite matching. Its terminal x is an edge at the outer endpoint of s_1. It cannot be high-face (a square containing s_2 would enlarge K). It cannot be a known low by a square: the unique square at vertex 2 cannot contain s_1, and a square containing s_2 is forbidden. It cannot be a known low by a pentagon, since that pentagon uses the middle path 2--1--outside(s_1) and contains vertex 1, which is not on any pentagon. No unmarked low is available at s_2 because it belongs to no square and hence all four ordinary closers are distinct. So the return must use its extra center s_0. But s_0 cannot be incident to the outer endpoint of s_1, as that would make a triangle through 0--1. Contradiction. The word (0,0,1,1) is the reflected case.

For reproducibility the private conditions and internal capacity survivors for the four square bits (bit j=b_j) are as follows: capacity-only masks 3,5,6,9,10,12,15; private-site conditions both pass only at 6 and 12. This uses the same exact compiler, with edge order e_0,e_1,e_2,e_3 then s_0,...,s_3, and actual matching explicitly indexed square-neighbor then spoke at each endpoint.

There is therefore no cluster with two pentagon incidences. Together with the previous exact mixed cover identity,
  2S+5T−N = (2S+2c−N_Q) + (I−2c) + Y,
we have I≥3c, so 2S+5T−N≥c. The crucial new point is not a larger generic square-density constant, but the impossibility of using *just a single literal edge* to pay for a whole square cluster. All these results remain restricted to fully pinched components.
