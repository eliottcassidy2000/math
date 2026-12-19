# Cap four changes the exact one-parity cooling ambiguity to (log₂3)/3

Extend [Kaczynski's cap-three odd-probe count](https://github.com/eliottcassidy2000/math/blob/256a874ab6dc9fcbcc5b2d5d2e3d2884d452f835/research/gilbreath-one-parity-cap-three-exact-fiber-entropy.md) to all-hot fronts on {2,3,4}. For either chosen parity of positive hypothetical half-gaps, the largest fiber of the full first-cooling map has log₂ size (log₂3)n/3+O(1). If the exact height histogram is fixed as part of each observable, the largest fiber has the *same limiting exponent*, with an O(log n) error. This is a synthetic query theorem, not a prime-gap hypothesis.

## The missing reflection marker

Let S_i be the old prefix sum, and R_i the largest allowed-parity integer ≤S_i+1. The exact map reveals R_i, the largest allowed h that first cools at i: even if it rounds down one unit, the incoming at i is x_i or x_i+1, and no earlier output is cold. Larger h stays hot through i.

For h≥2 the nominal outcome is the first index i with h≤R_i. In its entire preceding prefix, the folds stay in their linear subtraction branch. The only possible miss at the nominal index is incoming height 2 meeting a 4: its output is still 2. It then stays at 2 through the run of 4s, cooling at the first following 2 or 3 if there is one.

Write b_i=R_i−S_i∈{0,1} and D_i=R_i−R_(i−1). Take S_(-1)=0 and R_(-1)=the chosen parity bit, so the smallest eligible h≥2 is R_(-1)+2. A marker at i says that the *smallest* eligible probe of that bucket, h=R_(i−1)+2, misses nominal cooling at i. This happens exactly when x_i=4 and b_(i−1)=0. Through a consecutive 4-run the bit b stays fixed, so the marker run determines where every delayed probe next cools. In reverse, the observed map gives each marker from its marked smallest probe. Thus (R,markers) is exactly the data for h≥2. For odd probes keep the separate answer to h=1 as one additional entry.

## Two-state automaton and sharp rate

With rows indexed by old b and columns by new b, the transition matrices for D=2, D=4 unmarked, and D=4 marked are
```
M2 = [[1,0],[1,1]],   M4 = [[0,1],[0,1]],   M4* = [[1,0],[0,0]].
```
They follow from x_i=D_i+b_(i−1)−b_i and the visible marker test. Chunk a transcript into t twos followed by a four of either type. Such a chunk has length t+1 and its matrix has maximum row sum at most t+1. Since ℓ≤3^(ℓ/3) for every positive integer ℓ, the product is O(3^(n/3)), including the terminal run of twos (row sum at most t+1). The separate h=1 read can only shrink the fiber.

For the lower bound, put the initial bit b at 1 using a sentinel 3 for even probes or 2 for odd probes. In the odd case h=1 cools at that sentinel, so never distinguishes the continuations. Each three-site transcript (2,2,4 unmarked) then offers exactly the packets 224, 233 and 323, and resets b to 1. Arbitrarily concatenate, with a fixed short terminal padding if necessary. Fixing the number of 224 packets fixes the whole histogram; some choice retains at least 3^m/(m+1) of the m-packet fiber. This proves the limiting fixed-histogram rate as well.

## Exact small replay

For each 1≤n≤9 enumerate the 3^n rows and each of the two probe parities. Probe up to the row sum plus one (anything larger never cools). The partition by actual response agrees exactly with the partition by rounded right edges, markers, and the h=1 report when applicable. For either parity the largest fiber sizes through n=9 are 1,2,3,4,6,9,12,18,27; the corresponding fixed-histogram sizes are 1,1,2,3,4,5,6,9,12. The proof uses the actual reflection at 4 rather than extrapolating the cap-three binomial clock.
