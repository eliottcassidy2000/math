# The second-gap switch composes in two independent variables

## An all-order physical continuation

In each of the 19/23 boards, replace vertices 3 and 4 by separately transitive chains of lengths r,s≥1, with identical inherited external contacts. Keep the edge at the switch physical (when there are clones, this means reverse every comparison between vertex 1 and the vertex-3 chain). Call the resulting strong tournaments T_−(r,s),T_+(r,s). Strong connectivity follows from that of the quotient and the existing return path through other blocks for any two members of one block.

Each chain is visited in at most two runs of any Hamilton path. Indeed each excursion between successive runs must cross from the out-neighbors to the in-neighbors of that chain. On the 19 side the crossings for vertex 3 are 0→1,0→2, all with tail 0; on the 23 side they are 0→2,1→2, all with head 2. Vertex 4 has only 5→0 on both sides. Growing the other chain copies no crossing arc in these lists. Two excursions would reuse the same pin, impossible on a Hamilton path.

Compress each maximal chain run to its label. If a chain is visited once, its whole internal order is forced. If visited twice, the choices for the first run are its nonempty proper subsets, and the second run is exactly the complement, both in their chain order. For chain 3 there are U=2^r−2 choices, for chain 4 there are V=2^s−2. Exact skeleton tallies in orders (11,21,12,22), where each digit is the number of runs of one chain, are (19,9,7,3) and (23,11,9,4). These are counts of words with at most eight slots tested against the quotient; they also follow from the four lengths r,s in {1,2} after subtracting shorter-run readings. Therefore for X=2^(r−1), Y=2^(s−1),
\[
 H_-=12XY+6X+2Y-1,\qquad H_+=16XY+6X+2Y-1,\qquad H_+-H_-=4XY .
\]
No asymptotic or extrapolation is involved. One 2-run block with a pinned return is the binary register; the gap mechanism needs two independently chosen block subsets to measure the mixed term. In the two-block state (X,Y), increasing r or s doubles its corresponding axis and preserves the marked switch. The counts 63 and 79 are the r=s=2 rung.

## Two different readers select the same quotient at 3 and 7

Write X=2^a and P=10X+1. Then
\[
 H_-(a,1)=3P,\qquad H_+(a,2)=7P
\]
where the second argument now denotes the exponent b=s−1. Hence one source address produces the paired strong counts 3P and 7P, with different physical readers and the same independently chosen quotient. P=11,21,41,81,161,321,641,… . The P=21 address is especially revealing: it legally returns 63 and 147, but cannot promote the hidden quotient to its own tournament. This is not a proof of arbitrary prime quotients or of an infinite number of prime P.

Modulo 7, H_+ factors as (X+1)(2Y−1). Powers of 2 cycle through 1,2,4, so 7 divides H_+ precisely when b≡2 mod3. Checking those three Y residues in H_− shows 7 divides H_− precisely when a≡b≡1 mod3. This is a physical distinction between the two sides of the switch, not a congruence sufficient for exact target placement. At b=2 on the plus side even a gives P≡2 mod3, whereas odd a gives P≡0 mod3; this filters prime candidates without guaranteeing primes.

## A marked relative point-count lift over Spec Z

For each r≥1 define U_r as affine r-space over Spec Z minus two disjoint marked sections, the all-zero and all-one points. Likewise V_s. Realize each quotient skeleton as its own component, using a point for one run and U_r or V_s for two runs. These disjoint-union schemes S_− and S_+ over Spec Z have an actual decomposition, not only a virtual class:
\[
 S_+ \simeq S_- \sqcup \mathbb A^{r+s}_{\mathbb Z}.
\]
Match skeletons in each run class by any fixed ordering, and identify the residual (4,2,2,1) components by distributing (two marked points + U_r) times (two marked points + V_s). The choice of ordering need not be intrinsic, but it is made once over Z, rather than separately choosing a match in every residue field. This also yields a physical path-count bijection from the excess to pairs of unrestricted binary subsets, after matching the shorter list to a prefix of the longer one in each run class.

For every prime power q, all Frobenius extension counts then differ by q^(r+s), the trace of a single compactly supported Tate summand with geometric-Frobenius eigenvalue q^(r+s). For q=2 the points correspond to Hamilton paths by the split-choice construction. For q=2^f, the count agrees with replacing the two chain lengths by fr,fs; an F2-linear vector-space identification sending 1 to the all-one f-bit word identifies the two excluded sections. Odd q is a point-count specialization, not ordinary tournament path counting (indeed some residual factors have even cardinality). This is an actual common integral geometric carrier in a finite combinatorial sector, stronger than a numerical Euler factor analogy. It does not supply an absolute Frobenius on Spec Z, a shtuka over it, or the missing positivity formalism.

## Collatz: a growing shared address is not a fixed merge

Use the positive shortcut T(n)=n/2 for even n, (3n+1)/2 for odd n. A fixed word of t steps is (3^i n+c)/2^t with 0≤c≤3^t−2^t, and a similar signed word has |c|≤3^t−2^t. If the synchronized sources 3P,7P meet by two words of lengths ≤L (not necessarily the same length), equating their outputs gives an integer equation A P=B where A≠0, because equal slopes would identify a factor 7 with products of 2 and 3. Thus for the positive shortcut P<6^L, with the signed bound P<2·6^L. No bounded book of words can merge the entire family. The modular passes at 7 in the tournament move cannot stand in for the physical Collatz carry.

There is a sharper address-level statement down these particular rays. For a≥11, by the exact 11-step parity words of seeds 3 and 7, both seeds reach 1 at time 11 and each word uses five odd steps (seed 3 first arrives earlier then follows the 1,2 cycle). Hence
\[
 T^{11}(3P)=1+30\cdot3^5\,2^{a-11},\qquad
 T^{11}(7P)=1+70\cdot3^5\,2^{a-11}.
\]
For a≥16 there is no merge with both lengths ≤a−5, even asynchronously. For all t≤a−5 the lifted orbit shadows the corresponding base seed mod32, since each shortcut removes at most one binary digit. Every base value in both orbits is below 32. If two lifted values agree, the base values must be identical; then their remaining homogeneous terms would have to agree, which is impossible by the factor 7. This uses the *same integral lift* at all times, not an independent choice of residue representatives at each scale. It gives a family with delayed coalescence, not a proof of eventual coalescence or Collatz descent.
