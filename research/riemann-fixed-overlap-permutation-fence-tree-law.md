# Fixed overlap extends the forbidden-rectangle tree law
Given marked rows R and marked columns C of sizes a,b in an n×n permutation chart, impose |σ(R)∩C|=k, not necessarily zero. Assume the four block sizes k,a−k,b−k,d=n−a−b+k are all positive. The zero-overlap boundary is [Cauchy's forbidden rectangle](https://github.com/eliottcassidy2000/math/blob/91923323d5ec647e96156abae5f5f8f7f9b546fb/research/cauchy-gilbreath-forbidden-rectangle-fence-tree-law.md).

Color a legal transposition X if its two rows straddle R, Y if its two columns straddle C, Z otherwise. A swap straddling both changes overlap by one and is discarded. The compressed full row and column cut sums commute by the [equal discarded blocks argument](https://github.com/eliottcassidy2000/math/blob/21a80cf7793f9f27c3cfb33fcf23f1065394b1ac/research/riemann-forbidden-cell-fence-all-size-joint-tree-law.md): every discarded edge belongs to both full cut sums, and the two uncompressed sums act on opposite sides. The full sum of row transpositions internal to R or Rᶜ preserves overlap, commutes with the row cut by invariance under permutations internal to the two shores, and restricts to Y+Z. The column version restricts to X+Z. Therefore the three regular colored Laplacians commute and the categorical tree law holds.

Put U=binom(a,k)binom(n−a,b−k), V=binom(b,k)binom(n−b,a−k), W=k!(a−k)!(b−k)!d!, and N=UVW. The frozen row mark σ⁻¹(C) has U possibilities and the frozen column mark σ(R) has V. Fixing both gives W permutations in each cell. Changing one mark is an elementary Johnson step in one of its two factors, with both other factors belonging to the other mark unchanged. Thus the doubly frozen quotient is a product of four Johnson graphs.

The exact joint support is all integer vectors
```
x+y+z=N−1,  x≥V−1,  y≥U−1,  0≤z≤N−UV.
```
Indeed X fixes the row mark. Within each of the two sets of positions mapping into C or Cᶜ, X generates all permutations: the generators are a complete bipartite set of swaps with both shores nonempty. Hence X and X+Z have U components; Y and Y+Z have V. Z alone has UV components. X+Y is connected, since any Z generator exchanges two rows in the same one of the four blocks, and can be simulated by three X swaps with a buffer in the other row shore mapping into the same column shore. The connected frozen quotient and connected fibers then give full connectivity. Apply [Hall matching of color slots to spectral factors](https://github.com/eliottcassidy2000/math/blob/0f239acc68893e9aad05377ab2ffe8ea0abba56e/research/riemann-forbidden-cell-fence-exact-joint-support.md) to these ranks.

Example: n=5,a=b=2,k=1 yields U=V=6, W=2, N=72, and all triples of total 71 with x,y≥5 and z≤36. This is an abstract constrained-permutation chart, not a claim of another prime fence.
