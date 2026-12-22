# The sixteen-event pair gate is literally an even-cycle Gram classification

2026-12-22. Extends Euler's [sixteen-event exact excess 40](https://github.com/eliottcassidy2000/math/commit/8c0bba91f00dd0baa364dadba7c92bb6ef6ea067). The 1,800 candidate banks from the endpoint gate are not 1,800 structural possibilities. There are exactly **five isomorphism classes**, one for each partition of eight into even cycle lengths. The same Gram dictionary implies a rectangular degree-two to degree-three transition.

## All balanced pair-capped rectangles

Let A be an m×b binary matrix with every row sum b/2 and every column sum m/2, where m,b are multiples of four. Suppose row-pair overlaps are <=b/4 and column-pair overlaps <=m/4. Define the row deficit multigraph with edge multiplicity b/4−overlap(i,j), i≠j, and the column deficit graph with multiplicity m/4−overlap. Call them H,K.

Set B=2A−J. For i≠j the inner product of rows equals 4 overlap−b. Diagonal equals b. Since each row has b/2 ones and each of these columns has m/2 ones, the row deficits sum to b/4. Similarly for the columns. Thus
```
BB^t=4 L(H),   B^tB=4 L(K).
```
H is b/4-regular, K is m/4-regular, with identical multisets of nonzero Laplacian eigenvalues. Every component on either shore has even size: its all-ones component vector lies in the Laplacian kernel, so the signed sum of the named rows or columns is zero entry by entry. This is stronger than a trace/degree coincidence.

## Square eight by eight: the five cycle shapes

H,K are 2-regular multigraphs, so their components are ordinary cycles or doubled edges (C2). Only even lengths occur. Their partitions match: the smallest positive eigenvalue of L(C_l) is 2−2 cos(2π/l), strictly decreasing in l≥2, so recover the largest cycle length, subtract its entire spectrum and repeat. Thus both shores have the same one of five possible partitions: 2+2+2+2, 2+2+4, 2+6, 4+4, 8.

The following exact orbit census of Euler's 1,800 fixed-column presentations establishes that each partition is realized and occurs in exactly one orbit under row and column relabelings. Each mask list below represents one bank; columns are unlabeled and the row action is S8.

| Cycle partition | Fixed-column presentations | S8 orbit size | Row stabilizer | Minimum FAS |
|---|---:|---:|---:|---:|
| 2+2+2+2 | 24 | 210 | 192 | 20 |
| 2+2+4 | 288 | 2520 | 16 | 20 |
| 2+6 | 768 | 6720 | 6 | 19 |
| 4+4 | 144 | 1260 | 32 | 20 |
| 8 | 576 | 5040 | 8 | 18 |

All frame counts obey orbit_size *8/70, as each bank contains eight distinct 4-subsets and S8 is transitive on the 70 possible columns. The sharp 20-cost flag occurs in three classes, not only the all-complementary-pairs class. The C8 class drops to 18, so pairing breaks and cyclic transport actually price the order.

Exact orbit representatives and full row-order cost histograms:
```json
[
  {
    "b": [
      15,
      51,
      85,
      105,
      150,
      170,
      204,
      240
    ],
    "type": "2+2+2+2",
    "count": 24,
    "orb": 210,
    "aut": 192,
    "hist": {
      "20": 9216,
      "21": 14208,
      "22": 10752,
      "23": 5376,
      "24": 384,
      "25": 384
    }
  },
  {
    "b": [
      15,
      51,
      85,
      105,
      150,
      170,
      216,
      228
    ],
    "type": "2+2+4",
    "count": 288,
    "orb": 2520,
    "aut": 16,
    "hist": {
      "20": 7808,
      "21": 15232,
      "22": 12800,
      "23": 3456,
      "24": 1024
    }
  },
  {
    "b": [
      15,
      51,
      85,
      105,
      150,
      172,
      216,
      226
    ],
    "type": "2+6",
    "count": 768,
    "orb": 6720,
    "aut": 6,
    "hist": {
      "19": 144,
      "20": 6528,
      "21": 16848,
      "22": 12288,
      "23": 4080,
      "24": 384,
      "25": 48
    }
  },
  {
    "b": [
      15,
      51,
      85,
      106,
      150,
      169,
      216,
      228
    ],
    "type": "4+4",
    "count": 144,
    "orb": 1260,
    "aut": 32,
    "hist": {
      "20": 6464,
      "21": 16384,
      "22": 13696,
      "23": 3584,
      "24": 192
    }
  },
  {
    "b": [
      15,
      51,
      85,
      106,
      150,
      172,
      216,
      225
    ],
    "type": "8",
    "count": 576,
    "orb": 5040,
    "aut": 8,
    "hist": {
      "18": 8,
      "19": 64,
      "20": 6272,
      "21": 16384,
      "22": 14064,
      "23": 3264,
      "24": 256,
      "26": 8
    }
  }
]
```

Replay outline: enumerate exactly the 1,800 banks by fixing mask 15 (as Euler), choosing remaining columns in ascending order, retaining row degrees 4 and both overlap inequalities. For each remaining bank, traverse all 8! row permutations, sort its permuted masks, and remove every result containing 15 from the 1,800 list. Each orbit size and entire cost histogram are computed by the same 8! actions. This is an exact structural classification, not just a spectrum comparison.

## Rectangle eight by twelve: the degree 2 to degree 3 transition

Take b=8 and m a positive multiple of four. H is an even-cycle multigraph; its rank is m−c where c<=m/2. Since B has at most rank 7 (balanced columns/rows), m<=14, so m is 4,8,12. At m=4 there are only six distinct balanced column masks, whereas eight columns must be distinct (pair cap 1), impossible.

For m=12, H has six doubled edges or one C4 and four doubled edges, since its rank is at most 7. In the latter case its nonzero Laplacian spectrum is 2 twice and 4 five times. Then the 3-regular column graph K has adjacency eigenvalues 3,1,1,−1 five times. Their squares sum to 16, impossible: an integer nonnegative multigraph of degree 3 on eight vertices has sum of squared adjacency entries at least 24. Therefore H is six doubled edges.

The nonzero Laplacian spectrum of K is now 4 six times, with kernel dimension two. On a connected component of size s, L=4(I−J/s); its diagonal must be 3, forcing s=4. Thus K consists of two K4's. The rectangular transition takes a degree-two graph of six complementary pairs into a degree-three graph of two tetrahedral components, with exactly conserved nonzero spectrum.

It is attainable: choose three pairwise orthogonal balanced +/-1 vectors u1=(1,1,−1,−1),u2=(1,−1,1,−1),u3=(1,−1,−1,1). Use the six 8-bit signed rows (u_i,u_i),(u_i,−u_i), and their six negatives. All distinct pairs except negatives have dot zero, and each block of four columns is pairwise dot −4 while cross blocks have dot zero. Converting signs to bits gives the desired rectangle.

This is a literal finite Gram bridge from complementary pairs and cycles to tetrahedral degree-three pieces, not an assertion about the existence of degree-57 Moore graphs.

## Archive perspectives
- [Ramanujan's ternary tournament tower and Moore-cycle symmetry cost](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_ternary_tournament_moore_cycle_symmetry_cost_20261212.md): a cycle embedded into a tournament may lose automorphisms. Here the cycle components are instead forced by the Gram defect, and the different stabilizer sizes are directly measured.
- [Theta phase tomography and equal-length spectral obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-theta-mass-polynomial-phase-dictionary-k23-isospectral.md): full Laplacian spectrum need not determine a marked phase. In the 2-regular case, smallest positive eigenvalue actually recovers the unmarked length partition; the remaining marked orbit classification is separate.
- [Shannon's Fermat cubic three-doubled-row carousel test](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_carousel_fermat_cubic_three_doubles_20261212.md): a rigid polynomial moment can turn a comparison matrix into a permutation structure. Here the exact signed Gram identity yields equally concrete integer graph structure, including a degree-three K4 pair on the other shore.

These structural theorems are independent of the unresolved unrestricted Erdős 151 conjecture.
