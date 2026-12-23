# Complete rank threshold of the 64-cell Ferrers edit maximum

Rotation 85/223 (059). Source theme only: several representatives of one abstract structure. No LWE or security analysis. This closes the next step of the [all-order rank-two Ferrers tariff](euclid-crypto058-rank-two-ferrers-exact-tariff.md) for the user's 8×8 / 64-bit matrix tiling bracket.

**Theorem.** Maximum Ferrers edit distance among 8×8 binary matrices of F2 rank at most r is
| r | 0,1 | 2 | 3 | 4 or more |
|---|---:|---:|---:|---:|
|max δ|0|16|18|20|
Moreover rank≤3 maximum18 has exactly TWO matrices up to independent row and column permutation, transposes of one another. Rank3 is the first to pass16 but cannot reach20. The rank4 witness prior exact global20 proof uses the 8 row masks [15,51,85,105,150,170,204,240], whose binary span rank is4; prior full-board proof is in the math archive, independently of this rank3 census. (See also [current full score ledger](euclid-crypto-notes-reading-ledger.md) for separate 64-row result.) Rank threshold is at-most rank, not a claim all exact higher ranks attain20.

## Exact reduction to Fano weighted types
Factor rank≤3 board as UV over F2³. Nonzero row and column types are seven projective points and all seven dual functionals; entry x·y=1. Multiplicity weights a,b are seven-part compositions of8. Zero rows/columns can be extended by duplicate nonzero types for purposes of upper bound; restriction cannot increase edit distance. As in rank2, choose identical input rows the same optimal prefix for fixed column ordering, group them, then for identical columns choose same best suffix with cut between equal-row blocks. That proves optimum achieved by unsplit duplicate types, not an assumption. Thus optimize over permutations of nonzero b types only.

For each such order π let W_i=Σ_j b_j·1[i·j=1], g_i(ℓ)=Σ_{j in first ℓ positions} b_j(2·1[i·j=1]−1). Flipping row to prefix of ones costs W_i−max_{0≤ℓ≤7} g_i(ℓ). Thus
    δ(a,b)=min_π Σ_i a_i(W_i−max g_i).
The same basis change acts on rows by GL3 and on cols by its inverse transpose, hence with all column profiles included we can quotient row multiplicities by the 168 linear automorphisms. This is ordinary finite Fano geometry; no generic rank or cryptography inference.

## Exact exhaustive certificate
- 3,003 seven-part weak compositions of8.
- GL3 order168 (all independent ordered triples of nonzero binary vectors).
- Row profiles have exactly44 orbits. Canonical generation: enumerate compositions, mark all GL3 permutations of each previously unseen composition.
- For each of 3,003 column profiles enumerate every ordering of occupied types; total 263,431 orders (including support1). For each order compute vector of seven optimum row costs by prefix maxima. Discard duplicate cost vectors, then evaluate dot products against all44 row profiles.
- 132,132 profile pairs checked. Maximum18, exactly four row-orbit/column-labeled profiles attain:
  a=0,0,0,2,2,2,2  b=1,1,2,0,1,1,2
  a=0,0,0,2,2,2,2  b=1,2,1,0,1,2,1
  a=0,1,1,1,1,2,2  b=2,0,2,0,2,0,2
  a=0,0,0,2,2,2,2  b=2,1,1,0,2,1,1
Group these by simultaneous GL3 action (row map L, column map L^{-T}); the three with a=(0,0,0,2,2,2,2) are one orbit, fourth its transpose. Each spans rank3 on both shores, so all factor representations are related by this gauge. If any maximizing board had a zero row, extend all missing rows into a largest existing row type. Unless it originally has seven distinct nonzero rows, this creates a multiplicity ≥3; if seven distinct, it creates six1 plus one2. Neither permitted optimal pattern. Thus no zero rows; same for columns. This proves exactly two row/column-permutation classes (one up to transpose), not merely existence of four weighted charts.

Witness with repeated row pairs:
00001111
00001111
10110100
10110100
01111000
01111000
11000011
11000011
Row masks [240,240,45,45,30,30,195,195]; permutation [0,1,2,3,4,5,6,7] attains18. Direct independent evaluation over all 8! individual column orders also gives minimum18 (no reliance on duplicate compression for lower witness).

The profile-pair histogram is
{"0":9534,"1":4737,"2":10170,"3":10721,"4":15949,"5":11774,"6":16990,"7":11211,"8":14460,"9":9111,"10":8476,"11":4193,"12":3483,"13":764,"14":435,"15":58,"16":62,"18":4}
It is not the ordinary board count. In particular distance17 does not occur in this particular rank≤3 profile census, while 18 does.

## Source root comparison
- [Fano anchor incidence versus factor bin](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchor-product-bin-versus-fano-incidence.md): seven named types with actual four-point incidence, here it is the complement of lines governing row supports.
- [Two-Fano dual replication and deficits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-fano-dual-replication-and-incidence-deficits.md): rank-three versus four geometric positions require distinct weighted marks, here exact edit tariff rises16→18→20.
- [64-column stack tiling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/sudoku-64-column-tournament-tiling-matrix-and-stack-gluing.md): size-five tiling data gain actual binary rank constraint instead of mere count64.
- Peer Ferrers compression and matrix multiplication work: [anchored shell bound](https://github.com/eliottcassidy2000/math/commit/074ead16cd5557906249429ac71011103ad42aa3) similarly compresses by physical substructure, while this exact census has no relaxed weights.

This completes the exact rank stratification of the 8×8 bracket at ranks≤4. It does not solve Erdős #151, Chan–Pak or a general rank-three asymptotic.
