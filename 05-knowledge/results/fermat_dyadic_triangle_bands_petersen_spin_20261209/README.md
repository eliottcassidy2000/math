# Fermat triangle bands and the 3-by-5 Petersen spin atlas

Start from the [primitive Fermat circle criterion](../fermat_circle_cap_20261203/README.md), the [Berggren octahedral sibling determinants](../prime_cycle_surfaces_20261207/OCTAHEDRAL-FORKS.md), the [Petersen 3-by-5 atlas](../petersen_3_5_15_flat_and_spc_20261208/README.md), the [marked tiling refinement](../three_to_five_trace_tower_20261208/README.md), and the [square-sum endpoint lift](../squaresum_ferrers_three_bit_port_lift_20261209/README.md). There are two results: a constructive valuation band for the Fermat-triangle search and a literal quaternion lift on the Petersen edges. They do not imply that Fermat primes stop at five.

## 1. The sixth Fermat number: a second primitive triangle that splits it

Write \(F_n=M^2+1\), \(M=2^E\), \(E=2^{n-1}\). For \(n=5\), Euler’s small certificate is
\[
641=5\cdot2^7+1=5^4+2^4.
\]
Thus \(5^4 2^{28}\equiv1\) and \(2^{32}\equiv-1\bmod641\). To read this in the Gaussian chart, split the canonical point by
\[
1+65536i=(25+4i)(409+2556i).
\]
The identity is direct: the real pair contributes 10225−10224=1. Keep the first norm but reverse its imaginary sign. Then
\[
(25-4i)(409+2556i)=20449+62264i,\qquad
20449^2+62264^2=2^{32}+1.
\]
The parameter pair is primitive and odd/even, so its legs are 3458644095 and 2546473072. It is distinct from the canonical triangle from (1,65536). The two slopes modulo F5 are M and \(62264/20449\), both roots of −1. Their sum and difference yields gcds 641 and 6700417 respectively; this recovers both factors from the marked second triangle. More generally gcd\((F_n,M\pm y/x)\) gives the two complementary parts for any noncanonical primitive Gaussian point \(x+iy\), because each odd prime-power component sees one of the two simple roots of −1. The quotient division makes sense: a prime dividing both F_n and x would divide y, contradicting the primitive point.

This proves \(F_5\), the sixth Fermat number, composite. It does not exclude a later sixth *prime*; current verified status can be followed at [Fermat Search](https://www.fermatsearch.org/faq.html).

## 2. Split every composite Fermat circle into two exact dyadic bands

Assume n>=3 and F_n composite. Each p|F_n splits over the Gaussian integers and p=1 mod8 by the order of 2 (indeed p=1 mod \(2^{n+2}\) by the square supplement). Factor the specific canonical generator \(G=1+iM=\prod_{j=1}^{r} z_j\) up to a real sign, using one Gaussian prime-power orientation for each rational prime-power factor. Choose z_j with odd real part, and absorb the overall sign harmlessly. Write \(t_j=\Im z_j/\Re z_j\) as a dyadic slope and set \(d=\min_j v_2(t_j)\). Gaussian prime powers inherit odd real and imaginary divisible by four, since p=1 mod8 and the normalized Gaussian prime starts that way. Thus d>=2. No imaginary part in the list is zero (a real Gaussian integer contains both conjugate factors whenever its norm is divisible by a split prime).

A Fermat number is never a proper prime power: any odd factor of a prime-power exponent produces an odd geometric-series divisor of F_n−1; an even exponent would make F_n a square. So r>=2. One Gaussian prime-power factor has norm at most \(\sqrt{M^2+1}<M+1\), hence norm at most M and nonzero odd real part. Its imaginary part has magnitude less than \(\sqrt M\). This proves
\[
2\le d\le E/2-1 .
\]

Complex multiplication updates slopes via the **exact** law \(s\oplus t=(s+t)/(1-st)\) on \(4\mathbb Z_2\). At the precision \(2^{d+1}\), G therefore shows \(\sum_j t_j=0\bmod 2^{d+1}\). In particular the number of minimal-valuation factors is positive and even. On switching a subset S of Gaussian orientations, multiply G by the quotients \(\overline z_j/z_j\) with slope \(-2t_j/(1-t_j^2)\). The final slope obeys
\[
t(S)\equiv -2\sum_{j\in S}t_j\pmod{2^{d+2}},
\]
since \(E\ge d+2\). Thus the switched point has even coordinate of valuation exactly \(d+1\) iff S contains an odd number of minimal factors. Global conjugation sends S to its complement and preserves this test, precisely because there are an even number of minimal factors. Every primitive point occurs from these sign allocations (unique factorization; units and simultaneous conjugation only identify the usual unsigned, unordered points).

**Band theorem.** Exactly half of the \(2^{r-1}\) primitive triangles with hypotenuse a composite F_n have even Euclid parameter of valuation \(d+1\); the other half (including the canonical one) have valuation at least \(d+2\). Every composite F_n, n>=3, therefore has a primitive triangle whose even Euclid parameter has valuation at most \(E/2\), or equivalently whose even leg has valuation at most \(E/2+1\). A prime F_n has only the canonical parameter of valuation E. This is a strict restriction on where a second triangle must be sought; it is still a selection theorem conditional on compositeness, not existence of such a point at every index.

### Which prime factors turn on the first bit?

For each p|F_n, \(\operatorname{ord}_p(2)=2^{n+1}\). By [Gauss’s quartic criterion](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/abs/new-characterisation-for-quartic-residuacity-of-mathbf-2/ADE63986E983A67F88B8BE43769038FB), with normalized \(p=a^2+b^2\) and b even, 2 is quartic modulo p iff 8|b. Thus
\[
v_2(p-1)=n+2 \ \Longleftrightarrow\ v_2(b)=2.
\]
An exponent e on that Gaussian prime increases its slope valuation by \(v_2(e)\): doubling s gives \(2s/(1-s^2)\) and increases valuation by one; an odd-fold sum has leading term equal to its odd multiple modulo \(2^{v_2(s)+1}\). So if there is a p at this minimal congruence with odd exponent, d=2. The band theorem supplies a second such prime at odd exponent as well, and exactly half the triangles then have \(v_2(b_{\mathrm{Euclid}})=3\), i.e. \(v_2(\text{even leg})=4\). The F5 switch above lands exactly there: \(62264=8\cdot7783\). The replay also obtains d=2 and alternate points for F6 and F7 from their known factors.

There is an exact continuation of this bit, not merely a sign count. The slope group \(4\mathbb Z/2^k\) with the same tangent law is cyclic, generated by slope 4: doubling gains one valuation at every step, so its generated orbit has the full \(2^{k-2}\) elements. Converting the Gaussian factor slopes to this cyclic address, flipping a factor sends the canonical address to itself minus twice the factor address. Hence a product \(\prod_j(1+X^{-2\ell(t_j)})\) modulo \(X^{2^{k-2}}-1\) counts the actual signed Gaussian points in each residue. It retains their correlations at higher precision, while the first nonzero coefficient bit alone gives the parity law. This interfaces with the earlier affine [base-nine address clock](../aliquot20_base9_tournament_phase_decoder_20261209/README.md) and [decimal carry projector](../decimal_998001_synchronized_basin_cones_20261209/README.md) without identifying their operations.

When a resulting primitive triangle has its even leg larger, the square-sum reflection theorem applies. On the d=2 alternative band its even leg has valuation 4, making its maximal pure dyadic quotient a 256-place folded path. For F5 specifically the second triangle's even leg is smaller, so the large-square-chain theorem must not simply be invoked with that orientation. This separates the portable valve (valuation) from the local square-sum placement guard.

## 3. The genuine spin lift of 3, 5 and 15

Display Petersen as the disjointness graph on duads of five letters. An edge is a pair of disjoint duads; it records precisely the double transposition swapping the elements inside both duads. Its fifth, missed letter is the unique fixed letter of that double transposition. Thus the 15 edges are the order-two elements of A5, partitioned into five groups of three indexed by the missed letter. For each letter the three involutions plus identity are a Klein four group in its A4 stabilizer.

Now use A5 as the icosahedral rotation group in SO(3). Two distinct commuting half-turns have perpendicular axes: conjugation carries the second axis to itself, and the only invariant lines of the first half-turn are its own axis and lines in its perpendicular plane. In the double cover Spin(3)→SO(3) the three lifts in any fibre are therefore ±i,±j,±k in a suitable oriented orthonormal frame. Together with ±1 these are a quaternion group Q8. Different fibres meet upstairs in exactly ±1, since a nonidentity double transposition has only one missed letter. This gives **five quaternion groups, three lift-pairs per group, and 15 projective axes**; each of the 30 noncentral lifts in this union has order four. The sign in ij=k versus ji=−k is the datum a plain Petersen adjacency or unoriented axis cannot read. The stabilizer's quotient \(A_4/V_4=C_3\) rotates the three axes; indeed a lift of the order-three rotation conjugates the quaternion basis cyclically. This is an actual quaternion structure on the 3-by-5 atlas, not five copies chosen by numerical resemblance.

Under stereographic coordinates those six signed axes are the same octahedral configuration \(0,\infty,\pm1,\pm i\) as the three Berggren sibling determinant types, after choosing the frame identifying their three opposite pairs. The three matrices of Berggren itself are not being asserted to generate Q8 or to be icosahedral rotations.

Here Bott periodicity enters at the correct level: two anticommuting quaternion generators with square −1 give the real Clifford algebra \(Cl_{0,2}\cong\mathbb H\), and the marked central sign is a genuine spin datum. [Atiyah–Bott–Shapiro](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf) take the graded Clifford theory to the real 8-fold periodicity in KO. Neither the eight elements of a local Q8 nor the Gaussian mod-8 quartic criterion imply that periodicity; the operation in Bott is an eight-dimensional Clifford stabilization, whereas the arithmetic use of 8 is a congruence on a coordinate. This is a literal common spin/Clifford language with separate quantitative consequences, not an identification of the filters.

## 4. Degree two, degree three, and the three-to-five curvature refinement

For degree two, odd cycles \(C_{2h+1}\) are Moore graphs of diameter h; at fixed diameter two this is only C5. At degree three and diameter two, closing all nonbacktracking branches gives Petersen on 10 vertices and 15 edges. The Moore bound counts independent radius-two directions \(1+3+3\cdot2\), not simplex dimension or the branching degree of the Euclid tree. In the Petersen hemi-dodecahedral atlas an edge belongs to two pentagonal faces, so the same 15 edges give 6 faces on the projective plane (the 12 dodecahedral faces fold in antipodal pairs). Using square or hexagonal flat local geometry instead is a genuinely different closure condition, as the earlier index-five honeycomb counterexample shows. [Hoffman–Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf) give the distinct degree constraints 2,3,7,57 at diameter two.

For \(\{p,q\}\) regular map symbols the Euclidean condition \((p-2)(q-2)=4\) gives {4,4}, {3,6}, {6,3}; the strict spherical inequality gives {3,3}, {3,4}, {4,3}, {3,5}, {5,3}. The 1+2+2 refinement is literal: a self-dual singleton stays single, and each member of the dual flat pair supports two spherical choices on its designated rail. The projective dodecahedral atlas realizes the new 5-gon side of this curvature jump. The ternary Berggren recursion stays infinite, and a future Fermat prime would allow further planar constructible polygons without creating another Platonic solid. The strongest arithmetic transfer is the restricted triangle band in §2: it specifies a physical kind of second triangle that would certify compositeness, rather than treating the five solids as a counting proof for the prime list.

Run node replay.js for the exact Gaussian factorizations and alternate triangles at F5–F7, Euler arithmetic, Petersen fibre counts, and quaternion signs.
