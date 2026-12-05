# A simplex dictionary for tournaments, and the 18-residue handoff

This extends the [simplex/polygon axis note](../pollock_simplex_axis_20261203/README.md), the [older simplex/tournament ladder](../../../07-reflections/tournament-simplex-polygon-nplus2-ladder-s575.md), the [four-vertex tiling](../chanpak_mahler_backward_port_20261205/six-contacts-four-vertex.md), and the [18-period Pisano chart](../ramanujan_omission_pisano_19_20261204/README.md). The common principle is **boundary data first, independent interior choices second, actual global readout third**. The operations are not interchangeable. [Exact replay](replay.mjs).

## 1. Which part of a tournament really is a simplex?

The underlying graph is the 1-skeleton of an \((n-1)\)-simplex. A tournament assigns a direction **independently to every edge**; it is not just one of the two orientations of the geometric simplex. A transitive subtournament is an ordered simplex in the [directed flag complex](https://link.springer.com/article/10.1007/s41468-021-00068-0). A cyclic triangle is still a face in the underlying undirected simplex but not in that directed complex.

Order the vertices once, and write \(x\) for the backward-arrow edge bits. A cut switch adds a coboundary \(\delta u\), and the switching-invariant datum is the triangular face cochain \(\delta x\). Its values satisfy one XOR condition on **every tetrahedron**. Conversely any such assignment is obtained from an edge orientation: fix a root, take its incident bits zero, and use the root-triangle data to assign each other edge. The tetrahedron condition recovers every non-root face. There are exactly \(\binom{n-1}{2}\) independent bits. Alternatively, use any spanning tree to normalize the switch; one switch (modulo the all-ones vertex label) sets its \(n-1\) edges to any prescribed orientations. The Hamilton-path tree is special because its normalization gives the tiling view and the face bits then describe **exactly** the cut quotient.

This proof extends up the simplex axis. Put bits on the \(k\)-faces (\(k\ge1\)); change them by \((k-1)\)-coboundaries. Choose a root and normalize every \(k\)-face through that root to zero by the cone contraction. The independent \(k\)-faces away from the root number \(\binom{n-1}{k+1}\), a \((k+1)\)-simplex number as \(n\) grows. The data on \((k+1)\)-faces are charges with the XOR check on \((k+2)\)-faces. This is the actual transfer from dimension-indexed simplex counts to a family of relative tilings; it does not identify face parity with the presence of a cyclic directed face.

The integral real-valued version uses boundary-free circulations rather than XOR. Rooted triangle cycles form an integral basis of \(Z_1(K_n)\) (subtract the required triangles to clear all non-root edges). On the binary side, the Walsh characters \(\prod_{e\in S}(-1)^{x_e}\) surviving the cut quotient are precisely the even-degree edge sets. These are distinct statements over distinct coefficient systems, but both explain why triangles around a root replace an unstructured square of edge data.

Forgetting the path mark instead lands on an isomorphism class in the metagraph. In that quotient a class has \(H(T)/|\mathrm{Aut}(T)|\) tilings. The same count of free cells realizes two different quotients for different reasons; it does not make cut switching the same thing as vertex relabeling.

## 2. Hamilton paths use only odd-sized path blocks; 18 truncates the list

For signs \(s_{ij}\in\{\pm1\}\) on increasing ordered pairs, expand the product of \((1+\epsilon s_{ij})/2\) along each candidate Hamilton order and sum. For an edge monomial \(F\) to occur, those edges must form disjoint paths, including isolated vertices. Each path must be a contiguous block of any contributing order. If a component has odd edge length, its two orientations cancel. If every path has even edge length, then with \(b=n-|F|\) blocks and \(c\) nontrivial blocks the coefficient in \(2^{n-1}H(T)\) is exactly
\[
b!\,2^c\,\epsilon(F)
\]
where \(\epsilon(F)\) is the product of the signs incurred by orienting each block along the chosen reference order. Because its length is even, reversing any one block does not change that product. Equivalently, for a partition into \(b\) odd-sized vertex blocks use on each block the sum of the signed products over all its directed *orders*, permitting negative weight when an arc points opposite the order. Then multiply by \(b!\) and sum. The signs, not only the block sizes, are essential.

**Modulo 18** the oddness of \(H\) is known, so only the mod-9 computation remains. Since \(9\mid6!\), all terms with six or more blocks vanish. Thus:
* for odd \(n\), retain only partitions into **1, 3, or 5** odd-sized path blocks;
* for even \(n\), retain only **2 or 4**.

This is an exact truncation at any tournament order, including after a marked arc flip (in the difference only forests containing that arc matter). It does not reconstruct integer \(H\) from the residue. Under cut switching a path-forest monomial is multiplied by the sign of its endpoint boundary. Thus one can collect all terms with the same boundary before taking the second cut moment. Even-degree sets supply the invariant Walsh coordinates, while these path blocks supply the terms of a particular global readout; they are not the same basis.

A simpler local clock occurs in the colored metagraph totals. For \(n\ge4\), let \(m=\binom{n-1}{2}\) and \(\Omega=\lfloor(n-1)^2/4\rfloor\). The number of tilings is \(2^m\) and the number of blue complement-pairs is \(2^{\Omega-1}\). Modulo 18 the joint reading has exact period 12 in \(n\), since it depends only on \(m,\Omega\bmod6\). The twelve phases give eleven distinct pairs, with only \(1,2\bmod12\) aliased. This can be verified by substituting \(n=12,\ldots,23\). The repetition is a clock on aggregate counts, not a classification of the colored metagraph or its graph isomorphism types.

## 3. Pascal on the same 2-by-9 clock

For \(d\ge1\), the least period of \(\binom nd\bmod18\), or of \(S_d(n)=\binom{n+d-1}{d}\bmod18\), is
\[
2^{1+\lfloor\log_2 d\rfloor}3^{2+\lfloor\log_3 d\rfloor}.
\]
For a period \(T\), Vandermonde expansion forces \(\binom Tj\equiv0\bmod p^a\) for every \(1\le j\le d\); conversely those congruences suffice. The necessity follows one binomial coefficient at a time by evaluating at \(n=0,1,\ldots,d-1\). To achieve this simultaneously the required valuation is \(\nu_p(T)\ge a+\lfloor\log_p d\rfloor\). Sufficiency follows from \(\binom Tj=(T/j)\binom{T-1}{j-1}\); for necessity take \(j=p^{\min(\nu_p(T),\lfloor\log_p d\rfloor)}\), for which \(\nu_p(\binom Tj)=\nu_p(T)-\log_p j\) by cancellation of the valuations of \(T-i\) against \(i\) for \(0<i<j\). This is the specialization of [Kwong's minimum-period result](https://www.fq.math.ca/Scanned/27-5/kwong.pdf#page=4).

There is also a two-adjacent-digit rule that computes the **exact image**, not just the period. For \(i\ge1\),
\[
(1+X)^{3^i}\equiv 1+X^{3^i}+3(X^{3^{i-1}}+X^{2\cdot3^{i-1}})\pmod9
\]
by induction using cubing. Write \(n,d\) in ternary, \(b_j=\binom{n_j}{d_j}\). In the product expansion modulo 9 at most one correction survives. It only joins adjacent digits \(i-1,i\), with coefficient \(c_i\) of \(y^{d_{i-1}+3d_i}\) in \(n_i(1+y)^{n_{i-1}}(1+y^3)^{n_i-1}(y+y^2)\); set it zero if \(n_i=0\). The local degree is below nine. Thus
\[
\binom nd\equiv \prod_j b_j+
3\sum_{i\ge1}c_i\prod_{j\notin\{i-1,i\}}b_j\pmod9.
\]
A digit automaton can enumerate possible states rather than integers: keep the preceding \(n\)-digit, the product mod 9, the preceding-prefix product mod 3, and the accumulated correction mod 3. On adding a digit \(i\), update that correction by \(Z\leftarrow b_i Z+c_i P_{i-2}\pmod3\). One extra top digit suffices by the period formula. CRT then combines independently with mod 2 (both parities occur for every positive dimension). This gives a bounded-state procedure in the number of ternary digits of the dimension.

For example, if the leading ternary digit of \(d\) is 1, the simplex family hits **all** residues mod 18. In mod 9 hold the lower \(n\)-digits equal to those of \(d\); varying the corresponding \(n\)-digit hits each class mod 3. Changing the extra top \(n\)-digit alters the adjacent correction by any multiple of three, because the leading required digit is 1 and the correction coefficient has slope 1 mod 3. In contrast, if every digit of \(d\) is 0 or 2, residue 2 mod 3 is impossible (Lucas gives only 0 and 1). At \(d=18=(200)_3\) the mod-9 image is \(0,1,3,6,7\), and the mod-18 image consists of these and their translates by 9, despite period 2592. Long period and full coverage are different notions.

## 4. Exact simultaneous tetrahedral and octahedral coverage

Use common indices \(n\ge1\), with shifted tetrahedral \(T_0(n)=(n^3-n)/6\) and octahedral \(O(n)=(2n^3+n)/3=4T_0(n)+n\). Write \(n=3q+r,\ r\in\{-1,0,1\}\). Expanding the cube and dividing out 3 gives the **exact residue rule**
\[
O(n)-7T_0(n)\equiv r \pmod9,\qquad
T_0(n)\equiv \begin{cases}4q& r=0,\\q&r=\pm1\end{cases}\pmod9.
\]
At a fixed \(r\), the tetrahedral residue is therefore completely free. Modulo 2, \(O(n)\equiv n\) and \(T_0(n)\) is odd precisely when \(n\equiv2\bmod4\). For every fixed \(n\bmod27\) one can choose \(n\bmod4\) independently. The simultaneous parity options for one row are \((0,0),(0,1),(1,0)\), and two rows already give every parity option.

Consequently, for \(k\) rows and fixed total tetrahedral residue mod 9, the octahedral phase \(O_{\rm total}-7T_{\rm total}\) runs over every residue of \([-k,k]\). Combining with independent parity gives:

| Number of positive rows | Allowed mod-9 relative phases | Number of pairs modulo 18 |
|---:|---:|---:|
| 1 | 3 | 81 |
| 2 | 5 | 180 |
| 3 | 7 | 252 |
| 4 or more | 9 | 324 |

For instance a three-row pair with relative phase 4 or 5 mod 9 is impossible; all other phases and both parities occur. Four positive rows suffice, with every index chosen in \(1,\ldots,108\), by selecting the balanced digits then the \(q\)'s and combining the parity choices by CRT. This is a sharp local selector; it does not prescribe exact totals or prove either Pollock conjecture. The sequence \(3,5,7,9\) here is the growth of a sumset in a ternary quotient, not evidence for any coincidence with a path spectrum.

The older Pisano period 18 at moduli 19, 38, 76 supplies an independent recognizable clock on the **input** index \(n\). Synchronizing it here produces another exact consequence: at fixed \(n\bmod18\), advancing one whole clock step changes \(T_0(n)\bmod18\) by 15 when \(n\) is even and by 6 when \(n\) is odd, whereas \(O(n)\) changes by 6 either way. Thus even and odd Pisano phases carry respectively six and three distinct tetrahedral lifts, with three octahedral lifts in each. This joins the old 19/18 clock to the new residue calculation without assuming those distinct invariants are identical.
