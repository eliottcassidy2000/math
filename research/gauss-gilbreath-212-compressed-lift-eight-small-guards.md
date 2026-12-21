# The 212-form compressed lift uses eight guards through 43

The [maximally overlapped cap-six lift](https://github.com/eliottcassidy2000/math/blob/fd7f0498529fb0f41f65191728cfe64a6d5cdc06/research/gauss-gilbreath-full-cap-six-overlap-compression-212.md) can be guarded without large dedicated primes. Set short row 2 exactly 60 after short row 3 and keep other intervals disjoint. The entire 212-form family is admissible and all holes are struck using
```
17,19,23,29,31,37,41,43
```
beyond the base wheel. For this prescribed overlap chart, at least seven guards are necessary and the ceiling is at least 41. Using **only seven guards through 41** is impossible for the whole layout, although a unique such menu works on the four paired strips alone. We do not claim that eight is necessary with arbitrary primes, or that all eight primes through 41 are insufficient.

## Exact phases and guard checks

Use this order of primes, including the floating wheel coordinates at 7 and 11:
```
P = [7,11,17,19,23,29,31,37,41,43]
```
For the short 4×4 chart, row-plus-column phases are given by
```
C = [[1,7,4,3,11,16,22,3,10,35],[1,7,5,18,7,15,18,7,5,24],[1,8,4,18,7,15,19,32,12,24],[1,7,5,8,7,15,24,34,24,24]]
R = [[4,0,5,4,9,2,29,31,13,1],[4,0,5,4,4,21,29,31,0,29],[4,5,9,3,14,2,29,23,19,17],[0,0,0,0,0,0,0,0,0,0]]
```
Rows 2 and 3 differ by 60 at every prime. For the long 2×2 chart, in row-major tape order (3335,5135,3353,5153)+4264351, the phases are
```
L = [[5,7,1,9,4,12,9,2,2,1],[5,7,1,13,4,12,9,2,2,1],[5,7,1,9,4,12,13,2,2,1],[5,7,1,13,4,12,13,2,2,1]]
```
They are additive in the two binary choices. The phase is 1 at 2,3,5 for every root. At each remaining prime through 212 choose any common safe phase: these primes exceed 43 while the union of normalized retained offsets for the merged and unmerged intervals has fewer than 43 elements. Impose these phases by CRT, preserving the exact 60 shift, and separate distinct groups by modulus lifts. The same cutoff argument as in the 212-form construction gives admissibility. Composite guards are unconditional; simultaneous prime values remain conditional on Dickson.

## Lower tests

For the paired strips the root phases modulo (7,11) range over 4,1,3,2 possibilities in column order. Pair-strip retained offsets are U_j=offsets(5423+suffix_j) ∪ (60+offsets(3623+suffix_j)); a hole must pass the original five wheel primes. For each possible (7,11) phase, enumerate eligible hole masks at every prime p>11 through 67. Beyond 67 a prime cannot strike two holes because the offsets are even and at most 138 apart (p=69 is not prime). For each prime use at most one coverage mask, then price any leftover holes at one new prime each. This gives minimum standalone guard counts (6,7,6,7) across columns. In column 2 the first complete cover uses prime 41 even without a restriction on the number of guards.

The only common seven-prime menu through 41 for the four paired strips is [17,19,23,29,31,37,41]. Its numbers of admissible phase vectors in the four columns are 4,10,12,5. For each of the 2,400 combinations of those column phase vectors, the top row's phase change at each prime is a single scalar shared by all four columns. Attempt to cover its holes by these shared shifts while keeping every retained offset nonzero. No combination completes even the first top row, and independently none completes the second. This is a joint additivity obstruction not predicted by pricing isolated merged strips.

Replay outline: enumerate safe residues by testing retained offsets. Encode holes as a bitset and use unions of sets, with one residue per prime. For the top row enumerate the allowed row shift d at p and mark the pair (column j, hole t) exactly when t+C[j,p]+d=0 mod p. The same set-cover replay applies, using a BigInt bitset because each top row straddles four columns. Unions of the remaining masks give a sound pruning bound. For the upper check evaluate every even site from 0 through 138 in each merged strip and through 78 in each unmerged interval; it survives the displayed primes if and only if it belongs to the prescribed offset set. These comparisons were all performed on integer residues.
