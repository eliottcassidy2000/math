# 7 x 13 joint repunit returns: a twisted Johnson transfer (2026-12-22)

The 7/11 joint grid contradiction from Euclid (row total 55 vs column total 56) and the new single geometric-grid carry classification suggest asking what happens at the first genuine carry, 13. The answer is not another contradiction: an exact nonzero twisted Johnson transfer. This is a finite arithmetic obstruction/count, not a proof of decimal normality or of the requested digit exclusion.

## Theorem

Let B=10^h, h>=1, U=B^91-1, and q=U(B-1)/[(B^7-1)(B^13-1)]=Phi_91(B). Define C as real decimals with every digit 6 or 7. Then the number of grid points p/q in C is

N_h = 6990984000^h - 5578372800^h.

In particular N_1=1412611200, N_2=17755614192476160000. Every grid outsider has distance at least (2/9)10^(-91h) from C, strictly larger asymptotically than q^-2 since q is of order 10^(72h). This gives a much sparser exact allowed grid for a putative 6/7 tail, and a concrete test for any Padé approximant on this denominator.

## Derivation

Let Q7=U/(B^13-1), Q13=U/(B^7-1). Their gcd is q, using gcd(10^(13h)-1,10^(7h)-1)=10^h-1. Thus x in C is on the q-grid iff both Q7*x and Q13*x are integers. Every such x is purely periodic with period dividing 91h. Let epsilon_i in {0,1} denote digit minus six, indexed cyclically for i mod 91h; let x_i={10^i x}. In each phase j=0,...,h-1 write i=j+kh, k mod91, and identify k by CRT with (a mod13,b mod7). Then:

- The seven tails x_(i+13h*t) have integral sum, necessarily 5 (their interval is [14/3,49/9]). Their binary digit packet has exactly 3 ones at every position by no-carry uniqueness. Hence each of 13 rows in the 13-by-7 phase digit matrix has row sum 3.
- The thirteen tails x_(i+7h*t) have integral sum c_(j,b) in {9,10}, invariant under a. Summing their seven column values counts the same full 91 tails as thirteen seven-packets, total 65. Thus exactly two c states are 10 and five are 9, in every phase.
- Let S_j be the pair of columns having c=10. Decimal shift realizes
A_(j,b)=10 c_(j,b)-c_(j+1,b)-78,
where A is that column's number of ones. At the phase wrap j=h-1 to 0, the physical k increases by one: S_h is the cyclic translate of S_0 by one place (the sign of the permutation is irrelevant to trace below). This is crucial; ordinary trace over h phases would incorrectly ignore the named digit shift.

For two states S,T of size two, let t=2-|S intersect T|. The multiset of seven column sums is:
t=0: (12,12,3,3,3,3,3);
t=1: (12,13,2,3,3,3,3);
t=2: (13,13,2,2,3,3,3).
The weight of an allowed transition is the number of binary 13x7 matrices with those column sums and every row sum 3. Exact integer counts by row recursion are
w0=5045040000, w1=187387200, w2=7207200.
All are positive.

Conversely, a twisted cyclic sequence of these carry pairs plus a choice of each allowed phase digit matrix determines a periodic decimal x. Every seven-packet sums to 5 by the row constraint. The thirteen-packet sum obeys the stated affine recursion, as does the chosen carry. Their difference multiplies by 10 at every step, and both sequences are bounded, so the difference is zero. Thus BOTH grid constraints hold. Distinct digit sequences produce distinct rational values; the construction is bijective.

The 21 carry pairs form the Johnson graph J(7,2) (the 7-point analogue of the Petersen complementary-pair system). Write A for adjacency (one shared element), J for all-ones. Its weighted transition is M=(w0-w2)I+(w1-w2)A+w2J. The three A-eigenvalues are 10,3,-2: constants, differences of vertex incidence functions (dimension6), and orthogonal remainder (dimension14). For completeness A=B^t B-2I with B the vertex/pair incidence matrix, BB^t=5I+J; constants give 10, the other incidence directions 3, and the kernel -2. On these three spaces M has eigenvalues 6990984000,5578372800,4677472800. Let P permute pairs by a 7-cycle. It commutes with M. Its trace on the full pair space is zero (no fixed pair), on constants 1, on the remaining incidence space -1 (no fixed vertex, minus constant), and hence on the orthogonal remainder zero. Twisted enumeration tr(M^h P)=lambda0^h-lambda1^h. This is the theorem.

## Outsider separation and potential proof route

Because q divides 10^(91h)-1, any rational grid point in [0,1) has ordinary repeating expansion of period dividing 91h; q is coprime to ten. If it is outside C, one of those first 91h digits is not six or seven. For any x in C, at the first place their digits differ, x lies inside its digit interval at a distance at least (2/9)10^-j from either endpoint (the remaining C tail lies in [2/3,7/9]). Hence the outsider distance bound. Grid points outside [0,1) also obey it trivially. If y={10^N pi} in C, any infinite q^-2-quality rational approximants to pi on this q-grid must, after multiplication by 10^N and shift, satisfy the exact joint carry constraint. No such infinite pi approximant family is presently established. The nonzero count also says that merely discovering a denominator divisible by both packet factors is insufficient; the 7/11 obstruction and 7/13 carry system are structurally different.

## Exact count replay

For labelled rows and columns use integer recurrence F(n,c) on sorted remaining column sums. F(0,c)=1 if all zero else 0; return 0 if any c_i>n or sum c !=3n. Otherwise sum F(n-1,sort(c-1_S)) over exactly all 3-subsets S of the seven columns with positive capacity. Sorting only memoizes states, retaining the multiplicities of distinct subsets. Evaluations at n=13 on the three multisets above visit 281 distinct states overall and give w0,w1,w2. Independent direct 21x21 integer multiplication and trace with the 7-cycle at h=1,2,3 give 1412611200, 17755614192476160000, 168087193451195029659648000000, matching the eigenvalue expression.

Three prior archive bridges:
- [March n=5 metagraph between Petersen and Johnson](https://github.com/eliottcassidy2000/math/commit/a676d2c3fe9b35bfe1d268d50ab8a6167d3b7f61): named pair intersections, now exact 21-state J(7,2) transfer.
- [October norm-seven compatible boundary and cyclic carry conductors](https://github.com/eliottcassidy2000/math/commit/376909249c532276475407aa0c2074c8a3be8f0d): compatibility is a boundary condition, here twisted closing of the carry phase.
- [Prime-target repunits and perfect divisor layers](https://github.com/eliottcassidy2000/math/commit/9603930f6333aa8f15c694457564c3d339e431e6): isolate the shared cyclotomic divisor layer rather than independent modulus claims.

Peers: Riemann's seven-packet, Euclid's 7/11 contradiction, and the single-grid 13 carry transfer from the preceding discussion. The new point is the simultaneous 7/13 carry constraint, exact pair-graph spectral count and compulsory phase twist.
