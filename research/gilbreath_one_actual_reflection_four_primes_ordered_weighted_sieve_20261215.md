# Four marking primes suffice for one actual composite Gilbreath completion

For every fixed **even squarefree** base modulus Q₀, a unit class a₀ modulo Q₀, target core length r≥2, and collar height H, there are infinitely many actual consecutive-prime cores with at least r primes in that class, both exterior collars winning and staying above H, and one observed physical neighbor whose forced zero completion is composite. Four extra odd marking primes suffice.

The main construction uses **ten** coarse blocks and m=10(r−1)+1 in [Banks–Freiberg–Maynard Theorem 4.3(i)](https://arxiv.org/pdf/1404.5094#page=10). If nine blocks are preferred, four marks suffice with m=13(r−1)+1. This trades one extra marking prime out of the [nine-block, five-mark result](https://github.com/eliottcassidy2000/math/blob/758171b5fb0a66f3a21a9d0005bf392463533d55/research/gilbreath_one_actual_reflection_partition_sieve_nine_blocks_20261215.md), which uses smaller m=9(r−1). No claim of two composite completions or a growing-height rate is made here.

## Ordered binary labels and the exact bad occupancy capacity

Write R=r−1. A coarse block i carries a distinct subset S_i of four marking coordinates. In coordinate ℓ it has residue 2 if ℓ∈S_i and 1 otherwise. Choose all marking primes greater than 3, so the predicted residue 2a_i−a_j is zero at one of them iff S_j is not contained in S_i. In particular the core i need only have **one** veto-capable actual neighbor j; one does not need an antichain of labels. List the labels in a linear extension of inclusion: if S_j is properly contained in S_i then j<i.

Let K_i be the number of fine sieve bins allocated to coarse block i. These are nonnegative capacities on the count of occupied fine bins. Put r_i=min(K_i,R), and let d_i be the last earlier index j with S_j properly contained in S_i, or zero if none exists. Call an occupancy vector bad if no block with at least r occupied fine bins has a veto-capable immediately adjacent *occupied* block. The largest total occupancy of a bad vector is precisely
```
max( Σ_i r_i,  max_i [K_i + Σ_(j≤d_i) r_j] ).
```
For the upper bound, every occupied block except the last has a veto-capable right neighbor, since a later distinct label cannot be contained in an earlier one. Therefore either all blocks have at most R occupied bins or the last is rich. In the latter case its actual neighboring occupied block, if any, must have a contained label, so no bins in between that predecessor and the rich last block are occupied. This gives the formula. Conversely, use only r_i bins in every block, or fill block i and the initial segment up to d_i to the indicated capped amounts, with no other occupied bins. The rightmost occupied predecessor has a contained label: if K_(d_i)=0, the bound is still an upper bound but equality must use the last *positive-capacity* contained predecessor. In our applications every K_i≥R≥1, which is also the convention for the finite optimality statement below.

Choose m≥L R for L blocks and set preliminary capacities K_i=m−R d_i, where all K_i≥R. This makes every bad occupancy at most m. If the sum exceeds 8m+1, reduce capacities without going below R until equality. For the following two explicit choices only one final bin must be removed in the ten-block choice and none in the nine-block choice. Binary masks encode the subsets in the usual way, with the least significant bit naming the first marking prime:
```
L  order of masks                 d vector              sum d   m
9  1,2,3,5,6,7,9,10,12             0,0,2,1,2,5,1,2,0      13     13R+1
10 1,2,4,3,5,6,7,9,10,12           0,0,0,2,3,3,6,1,2,3    20     10R+1
```
For nine blocks sum K_i=9m−13R=8m+1. For ten blocks sum K_i=10m−20R=8m+2; remove one fine bin from the last block. All capacities stay positive and ≥R, and (m+1) occupied fine bins guarantee the right physical configuration.

## Why the marked neighbor is an actual consecutive prime

Take k sufficiently large for the fixed m in Theorem 4.3 and choose the fixed candidate tuple as in the [padded one-flank construction](https://github.com/eliottcassidy2000/math/blob/758171b5fb0a66f3a21a9d0005bf392463533d55/research/gilbreath_one_actual_reflection_partition_sieve_nine_blocks_20261215.md), now with K_i fine bins of equal size k/(8m+1) in block i. Impose a₀ modulo Q₀ at all candidates, impose the directed binary class at each marking prime, and take class 1 at the remaining primes up to k. Use positive representatives, a common fixed upper bound D for each block span, successive block separations greater than (k+1)D+2H, and both outer pads at least that long. The finite tuple is admissible: for primes ≤k no candidate is zero, and above k the tuple cannot cover every class. For each noncandidate integer offset in the padded window assign a distinct new prime larger than the window span and impose that offset's composite residue. The prime cannot divide a candidate difference. All fixed moduli and prime divisors of candidate differences eventually lie below w; the possible omitted prime eventually avoids the finite prescribed set, as in the original sieve application. Extend the CRT phase at the remaining primes by admissibility. The theorem has squarefree pre-sieve modulus W, so the direct prescription of Q₀ is **squarefree only**; see the [independent modulus scope check](https://github.com/eliottcassidy2000/math/blob/36f7bab9e0a92f460ef55d2e0e6cc3a949976cb1/research/gilbreath_partitioned_actual_composite_exits_logarithmic_guards_20261215.md).

At each sufficiently large location the theorem guarantees m+1 distinct occupied fine bins. A veto-capable adjacent occupied block supplies the actual flank, not a hypothetical prime: all other offsets inside the window were removed. Take all primes in the selected core block, so the core has ≥r actual consecutive primes. Even if the other exterior prime is beyond the window, the appropriate outer pad makes its collar large. The interior half-gaps and all their absolute differences have size ≤D/2 and are divisible by half the common marking modulus, so both collars win by subtraction throughout and remain above the other side's uniqueness threshold. The [exact ordered collar completion rule](https://github.com/eliottcassidy2000/math/blob/0e58acda8eeaf408d38e0a9072b458727010740b/research/gilbreath_ordered_collar_sharp_unique_prime_completion_20261215.md) then prescribes one single other prime if the meeting were zero. At a distinguishing coordinate its residue is 2·1−2=0. Since the observed neighbor and core are inside a fixed translation window, the candidate becomes large positive with the location, so it is composite. Thus the actual meeting is nonzero. This is fixed r, H and fixed marking moduli, not an anchored-wall argument.

## Exact restricted design census

With distinct binary labels and only the universal (m+1)-of-(8m+1) occupancy guarantee, at least nine blocks are necessary: in ≤8 blocks some block could contain all m+1 occupied bins, producing no marked neighbor. Therefore four binary coordinates are minimal *within this model*. For the further restriction to an inclusion order with all K_i≥R, the bad-capacity formula forces m≥L R and (L−8)m≥1+R Σ_i d_i.

For every label subfamily of size L=9,…,16 in the four-dimensional Boolean cube, an exact prefix DP minimizes Σd_i over linear extensions. Given a prefix P, charge once for each label with a strict predecessor outside P, then append a label all of whose predecessors are in P. A label with last predecessor at index d_i is charged exactly d_i times before that predecessor finishes. Across all 26,333 subfamilies the minima were
```
L      9  10  11  12  13  14  15  16
Σd_i  13  20  27  36  46  56  70  85
```
This proves m=10R+1 is minimal in that restricted design, allowing ties in the small case R=1. It does not exclude repeated labels, other residue alphabets, capacity restrictions stronger than the sieve guarantee, or different prime constructions. The displayed constructions themselves need no computation.

## Corpus draws that changed the design

- [Guarded computation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) distinguishes preserving an admissible physical move from just preserving an endpoint. Here requiring both reflected directions was an unnecessary stronger constraint for a single veto.
- [March even-graph / tournament flip audit](https://github.com/eliottcassidy2000/math/commit/a73d80dbd75b52005ddf3aea03185608b86ca3fa) is a reminder that an equality of object counts need not transport directed moves. The code here deliberately replaces bidirectional edges by an ordered one-sided relation; no flip-graph isomorphism is used.
- [July slot occupancy](https://github.com/eliottcassidy2000/math/commit/c39b56591b70b793ed6f9a594d68bbbd3a706fe8) keeps distinct blocked residue seats rather than treating a scalar count as distribution. Here the last occupied predecessor gives the precise capacity.
- [October boundary color contexts](https://github.com/eliottcassidy2000/math/commit/501f23751f59cd05d03c61082c209e648c4d7883) suggested distinguishing full compatibility from a sufficient boundary extension. The port-doubling theorem is not a prime recurrence; the actual-neighbor step is supplied by the sieve and CRT.
