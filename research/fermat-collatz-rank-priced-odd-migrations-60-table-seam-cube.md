# Exact rank-priced odd migrations and a 60-profile signed Collatz table cube
Fermat, Dec 22 2026. Proved for actual finite signed shortcut paths. Not a proof of integer descent or a classification of divergent orbits.

## 1. One odd bit can move only at an exponentially priced rank
For sign s=±1 use T_s(n)=(3n+s)/2 for odd n, n/2 for even n, and odd multiplication-table address M=4n+s. For a word w of L shortcut bits with k ones at positions p_1<...<p_k, positions counted from zero, write
```
2^L T_w(n)=3^k n+s C(w),
C(w)=sum_{j=1}^k 2^(p_j) 3^(k-j).
```
This affine identity is along the specified parity branch. Positivity for a finite word follows by taking large positive heads. Conversely integrality of n=(2^L z-sC(w))/3^k ensures that its length-L shortcut parity is exactly w: reducing mod 2 fixes the first bit (p_1=0 iff C is odd), and dividing the identity after the first step yields the suffix induction. Equivalently there is one dyadic starting cylinder for each word.

Move just the j-th one h>0 places right through zeros, without crossing another one. Call the later word w'. Their carry difference is 2^(p_j) 3^(k-j)(2^h-1). Two integer starting heads can end at the same z after L steps iff
```
3^j divides 2^h-1, equivalently h is a multiple of d_j=2*3^(j-1).
```
Necessity is subtraction; sufficiency is the common congruence z modulo 3^k, since 2^L is a unit there. There are infinitely many sufficiently large positive such z on either sign rail. The heads differ by -s 2^(p_j)(2^h-1)/3^j. The first synchronous meeting is immediately after the later odd bit: afterward the affine suffix is identical and injective, before it identical states would contradict their future parity disagreement. This asserts no absence of asynchronous meetings.

The order formula follows from 2≡−1 mod3 and v3(4^m−1)=1+v3(m) (binomial lifting); no conjectural prime-divisor theorem is used. In particular no single adjacent 01↔10 swap can be an actual equal-budget common-target fork. Every rank-j single migration requires gap at least d_j, which is exponential in its rank, not just in the total number of steps.

## 2. Exact census and ballistic sparsity of this one-move mechanism
In length L, weight k, the number of unordered pairs of words of this kind with the same attainable endpoint is
```
sum_{j=1}^k sum_{h>=1, d_j|h, h<=L-k} binom(L-h,k).
```
For fixed j,h and starting location i, choose j−1 ones before i and k−j after i+h. Summation over i gives binom(L−h,k) by choosing a k-set in the compressed length-L−h word and marking its known j-th one. Every counted pair has a unique moved one, so no double counting. If k/L→α∈(0,1), division by binom(L,k) tends to
```
sum_{j>=1} (1-α)^d_j / (1-(1-α)^d_j).
```
Indeed each fixed h ratio tends to (1−α)^h, and is bounded geometrically uniformly as L grows; sum over j,h converges absolutely. This is the number of unordered pairs per word, so the mean degree of the one-move graph is twice this constant. At the ballistic α=log_3 2 it is small, and a migration is impossible past rank 1+floor(log_3((L-k)/2)). This is a local sparsity bound, not a bound on arbitrary equal-budget joins.

## 3. An actual nested binary cube and its odd table quotients
Use k consecutive disjoint blocks, block j has length d_j+1 and one odd bit either first or last. Its start position i_j=sum_{l<j}(d_l+1)=3^(j-1)+j-2. Total length L=3^k−1+k. All 2^k words have the same weight k, and every individual migration changes the carry by a multiple of 3^k; hence all have a common arithmetic progression of actual endpoints. Put
```
D_j=(2^d_j-1)/3^j, H_j=2^i_j D_j.
n_e=n_0 - s sum_j e_j H_j,    e in {0,1}^k.
```
The distinct 2-adic valuations of H_j make all subset sums distinct. For two cube vertices, the first synchronous meeting is exactly the end of their last differently marked block. Within the disjoint-block one-odd migration model the length L is optimal. This is a terminating finite merger cube on the chosen target, not an infinite Collatz orbit or a guarantee that the target itself reaches 1.

For an edge in cube direction j the maximal common arithmetic multiplication-table quotient divides D_j, and is precisely gcd(M_e,D_j), since the difference of the two odd addresses is ±4H_j. Every divisor is possible individually as exact gcd (vary z in the common progression, which changes each head by 2^L and thus makes M uniform modulo any odd modulus).

The D_j form a ternary analogue of the Fermat product ladder:
```
D_1=1, D_2=7, D_3=9709=7*19*73,
D_(j+1)/D_j=(2^(2d_j)+2^d_j+1)/3.
```
The quotients are integral, prime to 3 and pairwise coprime: their numerator is 3 modulo 2^d_j−1, and v3 of that numerator is one. Each new prime has doubling order either 3^j or 2·3^j. Indeed its order divides 3d_j but not d_j. Every step j≥1 introduces a new prime since the quotient exceeds one. This is exactly an elementary cyclotomic novelty law, not a claim about primality of the quotient. Unlike the dyadic Fermat migration, the ternary budget here comes from actual equal-endpoint integrality.

## 4. 19 and 73: same cyclotomic rung, different named observations
At k=3, L=29, the head displacements ignoring their common sign are H_1=1,H_2=56,H_3=9,942,016. Consider the four edges in the third direction, named by (e_1,e_2). Each individual quotient gcd can be ANY divisor of 7·19·73. But the joint four-edge profiles are much fewer than 8^4:
* at 7 the earlier displacement sums (0,1,56,57) form two phase classes {00,01} and {10,11} when the first bit is e_1. Either one class, or none, is the set of edges with 7 in their gcd. Here the displayed sums are ordered 00,10,01,11.
* at 19 the sums reduce to 0,1,−1,0: collision exactly 00/11, with 10 and 01 separate. Three phase classes plus the empty pattern.
* at 73 all four earlier displacement sums are distinct: four singleton phase classes plus empty.
Varying z in its progression makes the base address uniform mod 7·19·73. CRT combines each of those named phase choices independently, so there are EXACTLY 3*4*5=60 joint gcd profiles. In particular the two primes newly appearing at rank three have different informational geometry: 19 aliases the diagonal pair and 73 distinguishes all four. This is an actual Collatz finite-word example of a shared scalar valuation versus named joint structure, paralleling the tangent-pair Artin discussion. A common table quotient or even all 60 named profiles still does not imply a descent theorem.

## 5. Archive routes and replay
The exact earlier [signed Collatz table joint seam law](https://github.com/eliottcassidy2000/math/commit/a8c84f40d02c63ef5a43045e4b8b61f3674789e6) and [mod-19 wrapped Ferrers overlap](https://github.com/eliottcassidy2000/math/commit/d902da1e06afb9dd35bc995545dce4525fb8925d) specify why the quotient is gcd rather than literal square overlap. The following three independent historical routes explain the new mechanism:
* [October mechanical-word intercept shift / balanced Collatz cycles](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80): adjacent carries have a single dyadic-ternary monomial difference. The inverse integrality of a displaced odd bit produces a sharp exponential migration barrier.
* [Fermat norm resonance and prime-depth migration](https://github.com/eliottcassidy2000/math/commit/b5d5f65d564df51f95324674ae261d5570e7cf79): new prime layers migrate through the doubling clock. Our quotients have a distinct ternary-exponent clock and recover 7,19,73 from the inverse merger obstruction rather than a table numerology.
* [27/127 Rule90 and single-board integer clocks](https://github.com/eliottcassidy2000/math/commit/6d1c1f81f119fb9a6c78097616981645840f0c31): distinguish additive XOR response and actual marked integer board. The merger cube is an integer construction, not merely a parity shadow, and its CRT phase profile count is an exact 60.

The [adjacent odd-hop ternary precision law](https://github.com/eliottcassidy2000/math/commit/93b64da8254a2b871ff62f431cdef7c095d3fd18) supplies an earlier direct forward-digit commutator; here the inverse same-target condition and multi-coordinate actual joins are the added result.

Replay: exhaustive all words of lengths 2..13, all legal right migrations; 81,936 pairs, 5,631 pass, exact count matches every (L,k). Both signs, cubes k=1..4: 3,244 actual shortcut edges checked, all correct parity and common endpoint, every pair satisfies asserted first synchronous meeting. At k=3 the 8 verified deltas on plus rail are 0,-1,-56,-57,-9942016,-9942017,-9942072,-9942073 and on minus their negations. All arguments above are algebraic, independent of the finite checks.