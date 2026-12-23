# Three-shore joint budget: exact 3 or 4, not the exponential bound

Extends the [three-primary bad-index theorem](https://github.com/eliottcassidy2000/math/commit/87dc3807a101a4ca86470901a73da56a4cadec96), the [unmarked classification](https://github.com/eliottcassidy2000/math/commit/141f27ce1a105701c7df95613aa25636f680ab82), and the peer Boolean matching elimination.

For scalar top primary layers at three distinct primes, or vector-valued elementary layers, call a subset successful if its sum is nonzero in every layer. Suppose some successful subset exists. Let S be any inclusion-minimal successful subset, and D the indices contained in no successful subset. Then

**|S|+|D|≤3 for three odd primes, and ≤4 if one prime is 2. Both bounds sharp.**

This is stronger than bounding minimal witness and bad set separately. It also bounds any Boolean list with exactly one successful subset.

## Reduction
On the restricted list S∪D there is exactly one successful subset, S: proper subsets of S fail and every set intersecting D fails. Choose a linear functional in each primary layer detecting the sum of S; failure of a vector layer implies failure of the scalar layer, so the projected list still has exactly one successful subset. Thus it suffices to work in three prime fields.

If a row is itself successful, the unique subset is that singleton, and the existing three-shore bad-index theorem gives the result. We treat the case where every row vanishes on some shore, and hence contains at most two nonzero coordinates.

## A simple matching proof excluding large lists
Choose one zero coordinate (direction) for every row. The character product on the Boolean cube has 8 exponential terms and is a nonzero multiple of the delta at the unique successful subset. For each chosen zero coordinate j, both endpoints of every j-edge in the expansion's 3-cube have the same exponential factor along that row's slice. A slice difference with that factor eliminates both terms while preserving a nonzero delta: both factors are nonzero. Four distinct rows assigned to a perfect matching therefore make uniqueness impossible. The 3-cube has a perfect matching with direction counts (4,0,0) or (2,2,0) and every permutation thereof; in the latter case use a different direction in each of the two parallel square faces.

Thus if direction-assignment counts c_j have sum of even parts at least 4, uniqueness is impossible. This always happens at n≥6. At n=5 every assignment must have all three counts odd, of type (3,1,1). A row with two zero coordinates would let us shift one assignment between directions, making two counts even. Consequently all rows have exactly two nonzero coordinates; there are three rows A_i=(a_i,b_i,0), one B=(a_B,0,c), and one C=(0,b_C,c_C).

If no mixed-support pair is successful, the pair sums force all A identical (a,b,0), B=(−a,0,c), C=(0,−b,−c). Either 2a or 2b is nonzero (distinct primes), giving a successful subset consisting of two A rows plus C or B respectively. There are three choices of that pair of A rows, contradicting uniqueness.

If the unique successful mixed pair is B+C, all A still coincide, and the same argument produces another success. Otherwise assume, by symmetry, it is A_1+B. Both other A rows are (a,b,0), A_1=(a',b,0), a'≠a, because all A+C sums fail and A_2+B,A_3+B fail. If char(b) is odd, A_1+A_2+B has coordinates (a',2b,c), all nonzero. If char(b)=2, then char(a) is odd; A_2+A_3+C=(2a,b,c_C) succeeds. Either contradicts unique pair. This excludes 5.

## All-odd improvement: exclude 4
First note a two-primary unique-success list has length≤2. If a full-support singleton exists, all other rows are bad and the known two-primary bad-index bound is one (alternatively their supports lie on a single shore, so adding two of them repairs the singleton). Otherwise assign each row to a zero coordinate; 3 rows force two in one direction, eliminating the 4 character terms by a parallel matching in Q2.

If any row of the proposed four-row three-primary list has support just one coordinate, project the other three rows onto the remaining two coordinates. For every successful projected subset T, either T itself or T plus the singleton-support row is successful in all three coordinates. Thus there would be exactly one successful projected subset on three rows, impossible. A zero row is immediately impossible (toggle it without changing a successful sum).

All four rows therefore have pair supports. The Q3 matching excludes support-type counts (4,0,0) and (2,2,0). Only (3,1,0) or (2,1,1) remain.

In the first case let A_i=(a_i,b_i,0), B=(−a,0,c). If no A_i+B works, all a_i=a. The three q-coordinate pair sums b_i+b_j can have at most one nonzero value (otherwise two successes with B). Hence at least two pair sums vanish, so two b_i are the same nonzero b and the third −b. Their nonzero pair gives one success and A_1+A_2+A_3+B=(2a,b,c) another. If exactly one A_1+B works, a_2=a_3=a and a_1=a'≠a. Both A_1+A_2+B and A_1+A_3+B have nonzero common coordinate a', so avoiding success requires b_2=b_3=−b_1. Then A_2+A_3+B=(a,−2b_1,c) works, a contradiction in odd characteristic.

In the second case there are two A rows, B,C. If no mixed pair works, the two A rows coincide and both 2A+B and 2A+C work in odd characteristic. If B+C is the only mixed pair, the same A coincidence gives a further success. If A_1+B is the unique mixed pair, A_1+A_2+B has nonzero common coordinate a_1 and q-coordinate 2b, hence works. This completes the exclusion.

## Sharp witnesses and replay
Modulo 30, (2,3,3,3) has unique full-order subset all four. More generally for primes 2,p,q choose a=(0,−1,1), b=(1,0,−1/2) so the three b's plus a may need adjustment if p=3; a uniformly valid construction is anchor s=(1,1,1), repeated d=(1,−1/2,0), three copies, provided p is odd: s+d,s+2d,s+3d fail at 2,p,2 respectively and d-only subsets fail at q. The anchor is the unique successful subset. For all odd primes use s=(1,1,1), two copies d=(−1,−1/2,0); again unique success is s. This proves sharpness for every fixed triple.

Exhaustive scalar unique-success search of four-row nonunit multisets at moduli 30,70,105 found witnesses of unique successful size 2,3,4 at 30 and 70, and none at 105. The all-odd theorem above is independent of modulus size.

## Archive connections
* [Fixed marked CRT rows](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/05-knowledge/results/littlewood_crt_fixed_marked_rows_nonadaptive_barrier_20261212.md): marks are named rows, not just an aggregate frequency.
* [Cubic floor walls and divisor readout](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/weil-cubic-floor-walls-and-optimal-divisor-readout.md): primary-layer atoms encode vanishing support; here the mixed pair sums retain the missing affine information.
* [Minimum-range Gilbreath prime-wheel pulse](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/fermat-gilbreath-minimum-range-all-depth-prime-wheel.md): odd/even distinction is a genuine local multiplicity cutoff, here on a repeat block, not a claim about actual prime adjacency.

No global arithmetic-shtuka, prime distribution, or Collatz claim.
