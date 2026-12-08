# Petersen triality over F4, Ogg centralizer flags, and prime budgets for simple groups

This advances the [three Petersen edge maps](three_to_five_duality_berggren_platonic_petersen_faces_20261208.md), [Ogg/Mazur cut code](cube_ogg_torsion_cut_code_20261203/README.md), [level \(1,2,6\) prime filtration](monster_levels_square_sum_7_21_20261022.md), and [2184 subgroup comparison](monster_baby_2184_projective_subgroup_residual_20261205/README.md).

## The three edge labels are actual scalar multiplication

Identify \(A_5\) with \(\mathrm{SL}_2(\mathbb F_4)\) acting on the five projective points of \(\mathbb F_4^2\). The action is faithful (the scalar center is trivial) and its order is 60, so its image is the index-two subgroup of \(S_5\). A nonzero vector has stabilizer a unipotent group \(V_4\), precisely the even pointwise stabilizer of the three pairings on the four labels outside its projective point. The same \(V_4\) fixes each of the three Petersen edge marks with that singleton. The two transitive \(A_5\)-sets therefore have a common homogeneous-space model \(A_5/V_4\). There is an \(A_5\)-equivariant bijection
\[
\{\text{15 marked Petersen edges}\}\simeq\mathbb F_4^2\setminus\{0\}.
\]
It is determined by one choice of a nonzero vector on the matching projective line. The three choices, or the comparison permutations of the three edge maps in the preceding note, are multiplication by \(1,\omega,\omega^2\). Thus the five triples are literally the five nonzero \(\mathbb F_4\)-lines. A binary four-coordinate system is now available through restriction of scalars, not merely because \(15=2^4-1\).

An uncolored edge admits all three readings. A coloring is unchanged under a nonidentity scalar iff it is constant on each of the five triples. The 15 rational torsion groups of [Mazur](https://www.numdam.org/item/PMIHES_1977__47__33_0.pdf) split by rational 2-rank into five odd cyclic, six even cyclic, four noncyclic groups. Thus no labeling of them on these edges can make the 2-rank invariant under triality. If one may label arbitrarily, at least two sites change 2-rank and this is sharp: take four constant triples and one triple with two odd cyclic slots and one noncyclic slot. For a coloring of sizes \(7,4,4\) the analogous minimum is three sites, achieved by one rainbow triple. These are information-loss statements, not invariant identifications of arithmetic names with particular edges.

## Two involutions give a new Ogg partition

Use the [Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/), the [Baby Monster ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) and the [Conway Co1 ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/Co1/). The centralizers are \(C_M(2A)=2.B\) and \(C_M(2B)=2^{1+24}.Co_1\). Their prime supports give a refinement of the [Ogg prime list](https://arxiv.org/abs/1809.07421):
\[
\begin{array}{c|l}
\text{both centralizers}&2,3,5,7,11,13,23\\
2A\text{ only}&17,19,31,47\\
\text{neither}&29,41,59,71 .
\end{array}
\]
The sizes are \(7,4,4\). This is not the older modular-level \(6,5,4\) split with \(Fi_{22}\) as bottom: exactly **23** moves from the middle of that split to the new core. For every odd \(p\) here, membership in a centralizer's support means some element of order \(p\) commutes with an involution of that class, by Cauchy's theorem. Thus for the last four primes no element of order \(p\) has even centralizer in \(M\); equivalently \(M\) has no element of order \(2p\). The label 2 is included as prime support, not by applying the order-\(2p\) reading to itself.

There is a natural *flag model* for this split, though no canonical assignment of a named prime to a vector. Let \(\tau x=\omega x\) on \(V=\mathbb F_4^2\), viewed over \(\mathbb F_2\). Any binary hyperplane \(H=\ker f\) contains exactly one complete \(\mathbb F_4\)-line: every line meets it by dimension, and if there are \(k\) full lines, \(7=3k+(5-k)\). Its triality images \(H,\tau H,\tau^2 H\) are the **three Fano planes through this common line** in \(\mathrm{PG}(3,2)\). Indeed \(1+\tau+\tau^2=0\), so the three distinct normals span a binary plane. They cover the 15 sites as a common triple plus three disjoint wings of four. Choosing one seven-point plane as the Conway-supported core and distinguishing the two outside wings fits \(7,4,4\) exactly. Triality cycles all three wings (12 points change color) while fixing the common line as a set.

More generally give the outside eight a binary affine tag \(g\) independent of \(f\), so its \(g=0,1\) colors each have size four. Then the exact drift under either nonidentity triality is **12 if \(g\) vanishes on the common line, 10 otherwise**. Of the other four \(\mathbb F_4\)-lines each has one point in \(H\), and its two outside points sum to that point. They share an outside tag precisely when the \(H\)-point is in \(\ker g\). If \(g\) vanishes on the common line, none of the remaining four \(H\)-points is in its kernel, so all four triples are rainbow. Otherwise two are rainbow and two have a repeated outside color, giving \(2\cdot3+2\cdot2=10\). Exactly 30 of the 210 ordered independent pairs \((f,g)\) give drift 12 (two valid \(g\)'s per \(f\)); the other 180 give drift 10. Thus retaining linear structure has a measurable cost beyond comparing three unstructured lists.

## Why 11 can persist while 89 changes the family

There are several separate readings of an integer as a prime label. Mazur allows rational torsion prime factors only \(2,3,5,7\); conductor 11 and 11-torsion level structure are different. In \(\mathrm{PSL}_2(q)\) for odd prime \(q\), the split cyclic torus has order \((q-1)/2\). At \(q=23,89=F_{11}\) its orders are 11 and 44, so both carry an order-11 torus clock (doubling also has order 11 in the multiplicative fields at both primes). But the groups have prime supports \(\{2,3,11,23\}\) and \(\{2,3,5,11,89\}\), respectively. In the latter exactly the defining prime 89 escapes the Ogg alphabet. This is a uniform way to retain local motion while changing the global allowed prime set.

For comparison the [level-11 curve 11.a3](https://www.lmfdb.org/EllipticCurve/Q/11/a/3), \(y^2+y=x^3-x^2\), has 25 and 75 points at 23 and 89, by direct enumeration. Neither has 11-torsion fixed by Frobenius. The Frobenius polynomials on its geometric 11-torsion reduce to \(X^2+X+1\) and \(X^2-4X+1=(X-7)(X-8)\) mod 11. The actions have orders 3 and 10, respectively, despite determinant 1 in both. This also separates a split torus in a rank-one simple group from an elliptic torsion clock with the same number 11.

## An exact finite slice of a uniform simple-group family

Let \(S_T=\{2,3,5,7\}\) be the rational torsion prime support; let \(S_C,S_B,S_M\) be the Conway, Baby and Monster support sets above. For a prime power \(q=\ell^a\ge4\), the prime support of the simple group \(\mathrm{PSL}_2(q)\) is contained in \(S\) iff \(\ell\in S\) and both \(q-1,q+1\) have all prime factors in \(S\), by \(q(q^2-1)/\gcd(2,q-1)\). The denominator does not remove the prime 2 for odd \(q\). The classical Zsigmondy theorem applied to \(\ell^{2a}-1\) supplies a prime \(r\equiv1\pmod{2a}\), apart from the standard \(2^6-1\) exception and an exponent-two exception. Because \(r\le71\), one only needs \(a\le35\); the exceptions already satisfy this bound. Exact trial stripping gives the following nested list (new \(q\)'s at each step; these count field parameters, not isomorphism types):
\[
\begin{array}{c|l|r}
&\text{new field orders }q&\text{cumulative}\\\hline
T&4,5,7,8,9,49&6\\
C&11,13,23,25,27,64&12\\
B&16,17,19,31,32,47,125,169,2209&21\\
M&29,41,59,71,81,289,1024,1681&29
\end{array}
\]
This is a precise separation between an infinite family and a finite prime budget, not a classification of subgroups of the Monster. For example \(q=81\) needs 41 from \(q+1\); \(q=289\) needs 29; and \(q=1024\) needs 41 although the defining prime is 2 in the smallest alphabet. The old list \((4,2,5,3,7,13)\) appears at the intersection of the \(q-1\mid24\) chart (which also allows 9,25) and the archive's preferred six-slot cycle; 2 and 3 do not give a simple PSL2 group, 4 and 5 give the very same \(A_5\), and 9 gives \(A_6\). The list product is \(5\cdot2184\); appending 11 makes it \(55\cdot2184\). The exact rank-one subgroup anchor is \(\mathrm{PGL}_2(13)\) of order \(2184=14\cdot13\cdot12\), realized as a maximal Monster subgroup by [Dietrich–Lee–Popiel](https://arxiv.org/abs/2304.14646). In contrast \(\mathrm{PSL}_2(27)\) passes even the Conway prime budget, yet it [does not embed in the Monster](https://www.cambridge.org/core/journals/lms-journal-of-computation-and-mathematics/article/classification-of-subgroups-isomorphic-to-mathrmpsl227-in-the-monster/EC47F5CA8DFDC3297A100F678BDEF665).

This gives a group-theoretic interpretation of the recurring distinction *arrangement versus count*. Uniform families possess a repeatable law for gluing their local operations (even permutations on more labels, or matrices over larger fields); the sporadics are exceptional finite simple groups outside those uniform families, but they can contain or fail to contain their local pieces in very precise ways. The prime alphabet supplies necessary numerical compatibility, whereas centralizers, fusion and actual incidences govern completion. If by infinite simple groups one means groups of infinite order, then \(A_{\rm fin}(\mathbb N)=\bigcup_n A_n\) and \(\mathrm{PSL}_2(\overline{\mathbb F}_\ell)=\bigcup_n\mathrm{PSL}_2(\mathbb F_{\ell^{n!}})\) are actual simple limit examples: any nontrivial normal subgroup takes a nontrivial intersection with one stage and therefore contains every sufficiently large simple stage. A sporadic group can still be embedded into such an ambient finitary alternating group via an even permutation representation; the distinction is not being barred from larger symmetry.

## Replay of the finite slice

For each permitted prime \(\ell\), run \(q=\ell^a\) for \(1\le a\le35\) with exact integers. Strip all powers of each prime in \(S\) from \(q-1\) and \(q+1\), and retain \(q\ge4\) iff both remainders are 1. The mathematical exponent bound makes this a full rank-one census, not an initial search. The elliptic counts use \(1+\sum_{x,y\bmod q}[y^2+y=x^3-x^2]\); at 23 and 89 the linear terms of the Frobenius polynomial are obtained from \(q+1-\#E(\mathbb F_q)\).
