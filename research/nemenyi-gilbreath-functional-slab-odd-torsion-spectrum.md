# Fixed-rank crown torsion spectrum with odd cycles

This complements [the even-cycle spectrum](https://github.com/eliottcassidy2000/math/blob/97d2d0b2ccace00ad4cb5354b6aacb37a7344595/research/littlewood-gilbreath-functional-slab-even-spectrum.md) and uses [the functional slab Smith law](https://github.com/eliottcassidy2000/math/blob/f66c981a8948288ba4b3d018e1e0fe088173f6b9/research/gauss-gilbreath-crown-functional-slab-smith-law.md). Work with partial loopless maps of m≥3 colors, odd inventory width K≥3, E even cycles, O≥1 odd cycles and exactly t odd cycles with odd *basin size*. All ranks below are mK−E. Define

    D = m K(K+1)/2 − K²,
    y = O−t,
    R = m−2E−3O−y,
    H = 2D−2E−3O−y.

No graph in the prescribed stratum exists if R<0. Otherwise the possible values of g in the Smith law are exactly the union of:

1. g=H−2h for 0≤h≤max(0,R−1);
2. If E≥1, each d with 1≤d≤R for which 2h≡H (mod d) has a solution 0≤h≤max(0,R−d−1).

The torsion groups are (Z/2)^(O−1) × Z/g when t≤1 and (Z/2)^(O−2) × Z/(2g) when t≥2. Read these as direct-product decompositions, not necessarily in Smith divisibility order. To get the whole spectrum at fixed rank, union these strata with the cycle-even theorem and the acyclic case if E=0. In particular if t is odd, g cannot be even: H has parity t. The number of odd-sized basins controls more than the exponent of the elementary 2-part.

## Exact reduction

Orient the bipartition of each even basin so its difference α_i is nonnegative and write its size as 2+α_i+2b_i, where b_i≥0 is the smaller side minus one. Let a=Σα_i. Odd basins take 3O+y+2c vertices in total, with c≥0: an even-sized odd basin costs one more than a bare triangle, while all excess above the individual parity minima comes in pairs. Let S be the total number of vertices in sink basins and let ℓ count their odd-depth vertices. Then ℓ≤max(0,S−1), and

    R = a+2b+2c+S,   b=Σb_i,
    2D−2ℓ−N = H−a−2h,   h=b+c+ℓ,

where N counts the vertices of all cyclic basins. For fixed a the available h lie in 0≤h≤max(0,R−a−1). To see the bound when S=0, h=(R−a)/2≤max(0,R−a−1) for even R−a; when S≥1, use h≤b+c+S−1≤R−a−1.

When a=0, all even basins balance, so g=H−2h. Start from E transpositions and O triangles, put one leaf on each of y distinct triangles, and realize h by h leaves entering a separate unedited sink when h>0. Other spare vertices remain unedited; this realizes every h in branch 1.

When a>0, g=d divides every α_i and therefore divides a and is at most a. The needed divisibility is H−2h≡0 mod d, since a is a multiple of d; the upper bound on h can be relaxed to max(0,R−d−1). Conversely, put exactly d leaves at one vertex of one transposition and none at the other. The only nonzero imbalance is now d. Build the odd basins and optional sink as before. The congruence makes the terminal gcd exactly d. No larger a is needed. The two mechanisms are separated sharply: even-basin leaves buy the divisor, and sink leaves buy an even shift, while an odd-basin leaf changes the parity before either purchase.

## Example and replay

At m=12, K=9, E=1 and O=2 (rank 107), the possible g values are

| t | g |
|---|---|
| 0 | 1, 2, 906, 908 |
| 1 | 1, 3, 905, 907, 909 |
| 2 | 1, 2, 904, 906, 908, 910 |

In particular t=1 admits Z/2 × Z/3, isomorphic to Z/6, but no even g; t=2 admits Z/4 in the small branch and Z/1820 in the large one. A direct labeled partial-map enumeration (873,607 maps in 3≤m≤7; widths 3,5,9) grouped by E,O,t, counted root-distance parity inside each basin, and matched all 72 admissible-or-empty strata. This is the finite edited arithmetic tensor, not a realization on consecutive primes.
