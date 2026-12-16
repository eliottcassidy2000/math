# One common prime-omission bank supports an entire ray of different limits

Fix the 770 width-eight prefix and continue with **full blocks only** on the original scale, so their marks are 90 modulo 120. Let λ be the least normalized limit for that itinerary. For **any L₀>λ**, there is one tree with a common finite stem and one omitted residue at each prime for its **entire union** of addresses, such that every real L≥L₀ is realized by some path with normalized mark limit L. In particular the family need not fix the limit in advance. A construction for the open ray with a bank independent of L₀, or for a bank including λ itself, is not claimed.

This uses the [single-path limit ray and polynomial sieve window](https://github.com/eliottcassidy2000/math/blob/ce5db302adfddd27065a1993f181402d5d6fee4c/research/gilbreath-infinite-doubling-train-limit-spectrum-closed-ray.md) and the [shared omission principle for branching paths](https://github.com/eliottcassidy2000/math/blob/0dcbcc7c1bf254395a9c90eb839364b59093dddb/research/heraclitus_gilbreath_fixed_limit_shared_prime_omission_tree.md). Here forks distribute target intervals rather than duplicate paths for one target. It is a synthetic admissibility result, not a realization by consecutive primes.

## Uniform control of the whole tree

Let J be the length of a common stem taken from a minimizing full-block path. Thus D_J/2^J≤λ. Start with the target cell [L₀,∞). At every q-th subsequent level, refine every bounded cell into its two equal halves. Split the unique unbounded cell [l,∞) into [l,l+1) and [l+1,∞). At intervening levels keep the cells unchanged. A path assigned to a finite real target eventually enters a bounded cell, and the cell's lower endpoints thereafter approach that target. At depth j the number of cells is at most 2^floor((j−J)/q).

Let z_j be a monotonically increasing integer strictly larger than the total number of addresses allowed through depth j, including all new children. One can use
```
z_j = 8J+2 + 8 Σ_(J<i≤j) 2^floor((i−J)/q).
```
At depth j, any newly introduced prime exceeds the size of the old union, because the previous cutoff exceeded that size. Choose a hole in the old union for each new prime, keeping all previously chosen holes. At a child of endpoint x, choose E so x+iE (1≤i≤8) all miss those holes. For p not dividing 120, there are at most eight vetoed choices of the residue of E; the residue E=0 is always safe for a full block. At 2,3,5 the progression E≡90 mod 120 is stationary. Therefore the [uniform interval sieve](https://github.com/eliottcassidy2000/math/blob/ce5db302adfddd27065a1993f181402d5d6fee4c/research/gilbreath-infinite-doubling-train-limit-spectrum-closed-ray.md#uniform-one-step-interval-bound) allows an integer window H_j≤C z_j^A, for fixed A,C, for **each** child, with the same already fixed holes. Enlarge H_j by a fixed constant for integer rounding. All children then avoid the same holes. Primes above the cutoff cannot be filled by that finite union, and each prime eventually receives a permanent omission.

## Targeted heights with strict doubling

Take q>A, and for j≥J set
```
R_j = Σ_(k>j) (H_k+2)·2^(j−k).
```
This converges because z_j grows at most like a constant times (J+1)2^((j−J)/q). Its normalized value at J is O((J+1)^A/2^J), so choose J large enough that L₀2^J−D_J≥R_J.

Give a child with cell lower endpoint l at depth j the window
```
[l·2^j−R_j−H_j, l·2^j−R_j].
```
The endpoint l can only increase along a path. Since 2R_(j−1)=R_j+H_j+2, the left edge of the new window is at least 2D_(j−1)+2. Thus every chosen mark more than doubles, which is exactly the local first-hit condition. The normalized window errors tend to zero (for fixed J they are O(2^(-(1−A/q)j))). Along a path for a finite real target, the lower endpoints converge to that target, so the normalized marks do too. After the path first enters a bounded cell, its bounded-cell approximation error is O(2^(-j/q)) up to a target-dependent factor. Hence the normalized convergence is exponential for every finite target.

Importantly, the prime-hole choices were made for all cells at each shared depth, not made after selecting a target. Branches that realize different limits are inside one and the same admissible union.
