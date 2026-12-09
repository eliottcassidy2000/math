# Lift the 8–9 square-sum chain and read just the Ferrers carry bit

This combines the [reflection-orbit theorem](../../../01-canon/theorems/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md), [marked 8/9–343 chart](../squaresum_15_endpoints_and_343_phase_lift_20261209.md), [golden carry cocycle](../zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), and the [three-slot tournament/Ferrers pyramid](../tournament_cube_zeckendorf_ferrers_packing_20261209.md). The result is a physical infinite square-sum family and a one-bit conditional decoder, not a proof for every square-sum order.

## 1. An exact folded path, not just matching endpoint numerals

Take a primitive Pythagorean triple with odd leg a smaller than the even leg b. Set A=a², M=b², B=M/2. The three allowed edge sums are A,M,A+M. On representatives 0,...,M−1, use reflections S(x)=A−x and R(x)=−x modulo M, treating fixed points as endpoints, not loops. The path from B to 0 is
\[
x_{2j}=B-jA\bmod M,\qquad x_{2j+1}=(j+1)A-B\bmod M .
\]
Both parities separately have distinct values since gcd(A,M)=1. Equality across parities would require j+k+1 divisible by M, but 1<=j+k+1<=M−1. The last value is 0 because A is odd; the previous one is A. Thus deleting 0 gives a concrete Hamilton path in the full square-sum graph on 1,...,M−1 with endpoints B,A. Other square edges are allowed in the full graph but not needed by this witness.

If B=8 and A=9 modulo 16, reduce the complete path modulo 16. It starts down the order-15 witness completed by appending 0:
\[
8,1,15,10,6,3,13,12,4,5,11,14,2,7,9,0.
\]
At 0 the next R edge is invisible in the quotient (the actual vertices are distinct), and the following block goes back along the entire list in reverse. At 8 the next R edge joins it to another forward block. In general the *literal chain* is a concatenation of M/16 complete sixteen-place blocks whose images alternate forward, reverse, forward. The number of blocks is odd on this rail, and deleting the terminal 0 cuts the final block at the 9-port again. This is the interfacial datum the 343 quotient does not expose: the two reflections dictate *which edge axially joins adjacent blocks*, not just where an isolated cyclic address lands. The same block proof works with the maximal dyadic divisor 2^v2(M) in place of 16 and the corresponding reflection step A modulo that divisor. It converts a cyclotomic/odd-cover viewpoint into an actual fold, though the phase along the path alternates rather than following one unoriented covering label.

## 2. Classify, then select both endpoint residues

Write Euclid's parameters o (odd), e (even), so a=|o²−e²| and b=2oe. Put k=oe/2. Then B=8k² and for every primitive triple
\[
A\equiv 1+8(k\bmod2)\pmod {16}.
\]
Indeed odd squares are 1 mod 8 and e² is 4 or 0 mod 8 according to the parity of k. So the [8 and 9] rail is universal precisely when v2(b)=2 among triples whose even leg is larger. On that rail necessarily B=8 mod 64, not just 8 mod16.

**No further joint dyadic restriction.** At any level L>=4 the allowed pairs are exactly B=8k² mod 2^L for some k, and A=1+8(k mod 2) mod16. To see sufficiency first work 2-adically. Choose Q=o² in 1+8Z_2 and let e=2k/o. The map \(Q\mapsto Q-4k^2/Q\) is a bijection from \(1+8\mathbb Z_2\) onto \(1-4k^2+8\mathbb Z_2\): its difference at Q,Q' is (Q−Q') times the odd unit \(1+4k^2/(QQ')\). Hence it is injective and then surjective between the congruence sets at each finite precision, compatibly. Every Q in its domain is an odd square. Squaring on a fixed odd residue class modulo 8 fills the corresponding residue class modulo 16, since the difference between squares in that class has one more factor of 2 than the original difference. This supplies o,e modulo a power of two as needed.

There is an integer primitive ray through any prescribed parameter pair. Fix compatible residues o0 odd, e0 even; take o=o0+2D t, e=e0+D t for a sufficiently fine power of two D. The difference C=o−2e is constant odd and nonzero. Every common prime factor must divide C. For each p|C exclude the one value of t mod p for which p|e, and take an arithmetic progression with step |C| by CRT. For large positive t in it, gcd(o,e)=1, o>e and e/o→1/2, which makes the odd leg smaller. Thus every admissible pair of dyadic endpoints has infinitely many physical primitive witnesses; no conjecture about primes is needed. For the period-based perspective these are actual Berggren twigs: for C<0, (o,e)=(2e−|C|,e) is the terminal move (m,n)→(2m−n,m) from (e,|C|), with the preceding ray (m,n)→(m+2n,n) on a fixed congruence subsequence. For C>0 use the sibling terminal move (m,n)→(2m+n,m). The simple example \(e=2+4t,o=3+8t\) is \((m,n)\mapsto(2m-n,m)\) after 2t repeats of (m+2n,n) from (2,1), starting at (5,12,13). This gives a concrete use of the ternary Pythagorean tree: choose depth on one ray, then choose the terminal chart; no new branch search is needed for each witness.

## 3. Jointly choose the dyadic endpoints AND the golden endpoint marks

Let alpha=1/phi. In the notation of the earlier Ferrers work the golden companion is \(J(n)=\lfloor\alpha(n+1)\rfloor\) and its error \(\epsilon(n)=J(n)-\alpha n=\alpha-\{\alpha(n+1)\}\). On the fixed-C ray above,
\[
A=(3e^2+4Ce+C^2)^2,\qquad B=2(2e+C)^2e^2.
\]
The column pairs of their degree-four and degree-three coefficients are (9,8) and (24C,8C). Their determinant is −120C, not zero. After substituting the admissible arithmetic progression for e, any nontrivial integral linear combination of A and B is still a nonconstant polynomial; multiplying it by alpha gives an irrational nonconstant coefficient. By [Weyl's polynomial equidistribution theorem](https://zenodo.org/records/2425535) and the torus criterion, \((\{\alpha(A+1)\},\{\alpha(B+1)\})\) is jointly uniform on the unit square **inside each prescribed admissible dyadic endpoint fibre**.

Any finite legal low Zeckendorf suffix is an interval of positive length in the error window. For fixed low support, the remaining contribution starts at the first allowed higher index. The infimum and supremum come by separately taking every odd or every even index there. The open intervals are pairwise disjoint at each depth: subdividing by the next digit divides the parent tail interval at the shared endpoint of the two geometric-tail extrema when both digits are permitted, and when the digit is forced the interval stays intact. Thus any pair of legal finite endpoint marks can be selected while keeping the chosen dyadic residues and an actual increasing primitive family. The two remaining coordinates are independent in density within each fixed ray; this is not an assertion of exact independence for individual consecutive t.

For the requested three bits, read weights (1,2,3) in that order. The five possible marks, in ascending error, are
\[
010,\ 000,\ 001,\ 100,\ 101.
\]
Their interval endpoints are \(-\alpha^2,-\alpha^4,\alpha^5,\alpha^3,\alpha^2+\alpha^5,\alpha\), and their widths are \(\alpha^3,\alpha^3,\alpha^4,\alpha^3,\alpha^4\). This gives all 25 ordered endpoint pairs of marks with product densities on each ray. In particular the original ports are 8=F6, 9=F6+F2, with marks (000,100) in (B,A) order. That same exact marked pair can be imposed on arbitrarily large boards at any allowed dyadic refinement. The physical path and the marks now come from a common selected source, not two existential arguments with different triples.

## 4. Read the sum only if the endpoint marks request it

The carry \(c=J(A+B)-J(A)-J(B)\) is \(\lfloor\alpha-\epsilon(A)-\epsilon(B)\rfloor\). Compare the sum of the two error intervals to the lower seam −alpha² and upper seam alpha. Here is the complete table of possible carries, in the sorted mark order above:

| | 010 | 000 | 001 | 100 | 101 |
|---|---|---|---|---|---|
| 010 | 0,+ | 0,+ | 0 | 0 | 0 |
| 000 | 0,+ | 0 | 0 | 0 | −,0 |
| 001 | 0 | 0 | 0 | −,0 | −,0 |
| 100 | 0 | 0 | −,0 | −,0 | − |
| 101 | 0 | −,0 | −,0 | − | − |

In 15 of the 25 boxes the two endpoint marks already give the carry. In the remaining 10 boxes read just the **F2 unit bit of A+B**. On the lower seam, the +1 rotation gives unit bit 1 and the zero branch gives bit 0; on the upper seam, the −1 rotation gives bit 0 and the zero branch gives bit 1. Proof: translate the clipped sum interval by the candidate carry and compare the result to alpha³, the cut between unit-absent and unit-present error intervals. Thus the additional bit is physical, determined by the sum's Ferrers decomposition; it is not a separate real-valued error measurement. The golden cocycle makes this like continuing a tournament construction with only a demanded endpoint read: the (000,100) branch at the original 8 and 9 never needs the third mark. On the rays above, all ambiguous boxes require exactly one bit in the worst case (both outcomes have positive density); their combined frequency is \(4\alpha^6+4\alpha^7+2\alpha^8\), about 40.3%. If one keeps the entire three-bit sum mark, exactly 65 ordered triples of marks occur, by the same clipped-interval test and joint equidistribution. These are simultaneous positive-density statements inside each fixed admissible ray.

## 5. Transfer atlas and replay

* **Geometric split versus transport:** the [five-piece tournament cube](../tournament_cube_zeckendorf_ferrers_packing_20261209.md) gives the same five legal marks, but here the fifth is a genuine phase interval in a rotation, with only two possible widths. The 65 triple count comes from glued intervals, not from counting polyhedral pieces.
* **Two small primes:** the parity axis selects the 8/9 rail. The ternary tree selects an actual primitive source via a fixed-tail Berggren word. This gives each mechanism its own job, rather than equating dyadic carry with ternary branching. A 16-block fold holds all old square edges as a witness; higher square edges can be left unread.
* **Torus / rational slope:** the constant determinant in the two top coefficients, rather than the visual closeness of the two legs, guarantees two-dimensional golden motion. When the second highest coefficients align, leading-scale two-variable readings may no longer distinguish the phases; keeping the lower cubic register here repairs that collapse.
* **8/9 and 343:** the earlier seven-sheet rotation shares a horizontal phase but selects a different modulus and a marked reflection. The present 16-fold transport is realized by actual edges in different square-sum graphs, not by assigning Hamiltonicity to the 343 clock.
* **Aliquot and cubic reader:** compare the [conditional phase reader](../tournament_selective_phase_and_prime_pair_reader_20261209/README.md). There only the remaining candidate pair asks for one extra edge bit. Here only rectangles crossing an error seam ask for the unit mark of the actual sum. The shared principle is a quantified, on-demand observation scheme; it does not identify aliquot evolution, modular Frobenius or Collatz dynamics with the square-sum path.

Run node replay.js. It checks the complete endpoint classification for moduli 16 through 512, literal square edges and the block fold in three finite boards, the interval table in exact Z[alpha] arithmetic, and witnesses all 65 allowed marked triples using exact integer Zeckendorf reads on the simple Berggren twig above.
