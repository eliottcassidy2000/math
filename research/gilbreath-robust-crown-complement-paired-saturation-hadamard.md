# Complement-paired crown wheels: exact saturation and the Hadamard obstruction

In the [disjoint-tile crown compiler](https://github.com/eliottcassidy2000/math/blob/e1bdf9179107565489623245474e8de37bc7623a/research/gilbreath-crown-compiler-sharp-robust-prime-budgets.md), require an additional symmetry: whenever a prime carries the cut S, a second prime carries its complement, with multiplicity. The primes are still distinct and fail independently. We price the resulting **complement-paired design**, not the unrestricted compiler.

- For m matched pairs and d directed witnesses per forbidden edge, its exact budget is twice the shortest binary length supporting m codewords of Hamming distance at least d. In particular the exact costs for d=1,2 are **2⌈log₂m⌉** and **2⌈log₂m⌉+2**, respectively.
- For even m≥4, the counting bound 4(m−1)d/m is attained at the first arithmetically possible d=m/2 **if and only if a Hadamard matrix of order m exists**.
- For m=q+1 with q a prime power, the exact saturation schedule (unrounded equality to the counting bound) is: when q≡3 mod 4, all multiples of m/2; when q≡1 mod 4, **all multiples of m and no other d**. In the latter case the unrestricted Paley crown already saturates at d=m/2. Thus complement pairing doubles the first saturation multiplicity, even though it can still approach the same asymptotic price.
- Odd m and the next even m+1 have identical saturation schedules in this paired model.

For example, the 14-pair layout can saturate with 26 unpaired primes at seven witnesses. A complement-paired layout at seven witnesses needs **at least 28** primes; at fourteen witnesses **52** paired primes are optimal. Neither claim prices wheel faults outside this compiler.

## Pairing removes orientation but not capacity

Keep one column from each complementary pair. A disagreement between row words i,j supplies exactly one witness in each direction across the two original prime columns; agreement supplies neither. Therefore the required Hamming distance in the representative bank is d, exactly. Distance one is ordinary injectivity. For distance two the even-weight class of the binary cube is an attaining set, and no larger set exists: toggling the first bit partitions the cube into adjacent pairs. This gives the first two exact budgets.

For m even, the unrestricted count follows by adding |S|(m−|S|) over the oriented cuts. At equality every cut is balanced and every ordered pair has exactly d witnesses. All words in the representative bank then have pairwise Hamming distance d. Its length is h=2(m−1)d/m, which forces m/2 | d since m−1 is coprime to m. Write d=ℓm/2. In ±1 notation the representative matrix has ℓ(m−1) columns and off-diagonal row products −ℓ. Append ℓ columns identically +1. The resulting m rows of length ℓm are mutually orthogonal. For ℓ=1 this is a square Hadamard matrix. Conversely normalize a column of a Hadamard matrix of order m to +1 throughout, remove it, and double the remaining columns by their complements. Orthogonality ensures the resulting directed witness count m/2 in both orientations.

If m≡2 mod 4 and ℓ is odd, not even three orthogonal ±1 rows of length ℓm can exist. Normalize the first row to +1 by column signs, split at the two equal parts of the second row, and require the third row to sum to zero separately on each part. Their common length ℓm/2 is odd. This excludes **every** odd multiple of m/2, not just the first. The argument works for rectangular banks; it does not silently assume a square matrix after repetition.

For q≡3 mod 4, [Paley's construction](https://doi.org/10.1002/sapm1933121311) supplies a Hadamard matrix of order m=q+1, and repetition realizes all multiples of m/2. For q≡1 mod 4, use the [two finite-field cut orbits](https://github.com/eliottcassidy2000/math/blob/9b325a1c1ed93975bedae233ff72de6eefb983b4/research/gilbreath-crown-eleven-through-fourteen-sharp-prime-budgets.md#the-26-column-saturation-for-thirteen-and-fourteen-rows), with 2q columns and q+1 rows. Its directed count is m/2. Adjoin the complement of every column to make the bank paired; the count doubles to m while equality in the cut bound persists. Repetition proves the stated saturation schedule. The parity obstruction explains exactly why the original two Paley orbits cannot already be a complementary bank.

## Add or remove one matched pair at odd size

Write m=2t−1. At saturation each cut has size t−1 or t, and every pair of representative row words has distance d. Add a dummy row bit to each representative column to make its total size t; on the partner column add the complementary dummy bit. The new cuts are all balanced on 2t rows. To see that the new row also has the right distance, take a sign column v on the old rows and let σ be its sum (±1). Its added sign is −σ. For old row i the new row inner product is −Σ_columns σ v_i. That sum is the sum of inner products of row i with **all** old rows, namely h+(m−1)(h−2d)=m h−2(m−1)d. The shared equality length is h=m(m−1)d/[2t(t−1)]=m d/t. Substituting gives inner product with the dummy row
```
−m h + 2(m−1)d = h−2d,
```
using (m+1)h=2md. Hence the added row has distance d from all old rows. Conversely remove any row from a saturated paired bank on 2t rows: every cut becomes nearly balanced and all old distances persist; the equality length is the same for 2t−1 and 2t. This proves equivalence without any assumption on how many representative columns use either of the two sizes.

The construction separates three common counts: the number of physical wheel primes, the number of complementary pairs of cuts, and the number of independent coordinates a decoder actually sees. It is not a statement about consecutive primes or the sharp budgets under arbitrary wheel layouts.
