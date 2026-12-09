# Two cusp axes, Rule 30 clocks, and an integral dictionary for all fifteen torsion types

**Results.** A Rule 30 spatial inverse word has four open boundary addresses but only six possible recurrent width spectra (including the empty word). Its two- and three-phase return clocks amplify different Mazur cusp statistics. A general integral clock operator has an exact Smith law; the two ranks at clocks 2 and 3 separate all fifteen Mazur types, and ranks at all clocks recover an arbitrary finite packet profile. None of this proves a Rule 30 center-column prize or a Chan–Pak interval theorem.

This continues the concurrent [all-fifteen cusp/tournament dictionary](../mazur_cusp_tournament_complexity_dictionary_20261209.md), using the rational cusp widths there, the earlier [Rule 30 decoder](../rule30_ternary_anchor_catalan_20261208/README.md), the [protected-slack / pointed-phase separation](../../../07-reflections/rule30-newton-fiber-wrap-and-staircase-codex-20260816.md), and [THM-3804, all-period amplitude Smith law](../../../01-canon/theorems/THM-3804-rule30-all-period-amplitude-lattice-smith-law.md). The cusp interpretation is the [polynomial-pencil contact identity](../fueter_polya_cusp_transport_20261209/README.md). For the local rule and predecessor background see [Wolfram's primary account](https://writings.stephenwolfram.com/2019/10/announcing-the-rule-30-prizes/). All torus/phase clocks below come from **spatial inverse transport of an output word**, not the temporal center-column sequence.

## 1. Two separate axes on a four-address block

Write two right-hand bits as a state \(s=2b+c\in\{0,1,2,3\}\). For given output \(e\), left permutivity of \(e=a\oplus(b\lor c)\) gives the next state \((a,b)\). Reading right to left, the two maps as image tuples are
\[
 T_0=(0,2,3,3),\qquad T_1=(2,0,1,1).
\]
For \(e_1\cdots e_k\) compose in that reading order, \(T_{e_k}\circ\cdots\circ T_{e_1}\). An open word has four completions, one for each right boundary; they can coincide at their left boundary. Closing the address after repeated laps retains only the periodic states. A periodic orbit of length \(\ell\) contributes one packet of width \(\ell\); its width counts laps, not the size of an input neighborhood. The recurrent sheet count is the sum of these widths. This is the finite counterpart of counting horizontal sheets and keeping vertical widths/contact separately.

| Output read right to left | Map | Left image | Recurrent widths | What it measures |
|---|---|---|---|---|
| empty | 0123 | 0123 | 1,1,1,1 | all four addresses |
| 0 | 0233 | 023 | 1,1 | two closed fixed sheets |
| 1 | 2011 | 012 | 3 | a genuine 3-clock |
| 111 | 0122 | 012 | 1,1,1 | same left image, different clock |
| 011 | 1000 | 01 | 2 | a genuine 2-clock |
| 01 | 2111 | 12 | 1 | one closed fixed sheet |
| 0100 | 3333 | 3 | 1 | synchronized in one lap |

A breadth-first closure of the two image tuples visits 41 maps including the identity. Certifying closure, rather than a cutoff on word length, gives all six spectra in the table (the two singleton rows have the same spectrum), maximal transient depth 3, 12 possible nonempty image subsets and six possible kernel partitions of the four addresses. See the accompanying exact replay. The image loss has an elementary explanation: the last letter's image never contains both 1 and 3, so the three supports 13, 013, 123 are impossible; the replay gives witnesses for all others. Thus the fifteen abstract nonempty supports and the fifteen abstract set partitions of four addresses are **not** natural one-to-one lists of Rule 30 states. The arithmetic dictionary below uses actual cusp data instead.

Even the exact image and width spectrum don't specify the collapse relations. The words 010 and 11010 give tuples 3222 and 2233. Both have image \(\{2,3\}\), one fixed orbit, and the same image ranks at every iterate. Their kernel partitions are \(0|123\) and \(01|23\): one collision triangle versus two disjoint collision edges on the same four-address comparison board. The six comparison edges are the edges of the old tournament cube before orientation; these collisions are **not** arrows. This is a concrete version of the older run-decoder result: forgetting which orientations were adjacent loses information even when the marginal counts match. It also matches the earlier protected-face observation that slack and phase marginals do not automatically produce their joint lift.

## 2. Tensor the actual clocks with the marked tournament transport

Use each rational cusp width \(w_i\) as a marked packet of \(w_i\) sheets, with a cyclic rotation \(T\), as in the concurrent dictionary. For the inverse word use its recurrent states (on which its map is a permutation). On the product rotate both factors simultaneously. A width-\(w\) packet paired with a Rule 30 clock of length \(m\) splits into
\[
 g=\gcd(w,m)\ \text{packets of width}\ \operatorname{lcm}(w,m)=wm/g.
\]
This follows either by orbit size or by recording the conserved difference of the two phases modulo \(g\). In particular
\[
 \#\operatorname{Fix}((T\times T_{\rm word})^k)
 =\#\operatorname{Fix}(T^k)\,
   \#\operatorname{Fix}(T_{\rm word}^k)
\]
on the recurrent product. It is the simultaneous clock, not independent rotations, that retains a relative phase.

The concurrent tournament formula says the minimum number of disagreements with the translated labeled board is exactly the number of even packets: each even packet forces one antipodal orbit to exchange its endpoints. Between packets no unordered edge is returned with endpoints swapped. For the 2-clock from 011 and 3-clock from 1 this gives the exact readings
\[
 R_2=\sum_i\gcd(w_i,2),\qquad
 R_3=\sum_{2\mid w_i}\gcd(w_i,3).
\]
The 2-clock forces *every* product packet to frustrate some edge. The 3-clock never creates parity frustration from an odd packet, but can triple how many forced negative orbits an existing even packet produces. A pure odd clock is therefore not just a slower even clock. The old upper corner \((\max w_i,\text{multiplicity at }\max w_i)\) concerns packet width and abundance; it is not the number of directed odd circuits that can be packed. The [19 versus 23 witness](../mazur_cusp_tournament_complexity_dictionary_20261209.md#4-the-first-missing-coordinate-for-chanpak-is-pairwise-circuit-overlap) remains a hard obstruction to replacing circuit overlap with return spectra.

## 3. The other gcd measurement is an integral Smith law

On one width-\(w\) packet define the boxcar amplitude map on \(\mathbf Z^w\), with circular indices,
\[
 (D_m A)_j=\sum_{k=0}^{m-1} A_{mj+k}.
\]
For \(m=2\) this is precisely the earlier Rule 30 amplitude lift on a declared period. Here \(m=3\) is an **integral comparison operator**, organized by the three-phase inverse clock above, not a claim that Rule 30 physically uses a ternary amplitude lift.

Put \(g=\gcd(w,m)\), \(d=w/g\), \(h=m/g\). The image consists exactly of the \(d\)-periodic vectors whose sum over one period is divisible by \(h\). Consequently
\[
 \operatorname{rank}D_m=d,\qquad
 \operatorname{coker}D_m=\mathbf Z^{w-d}\oplus C_h,\qquad
 \operatorname{SNF}(D_m)=(1^{d-1},h,0^{w-d}).
\]
Proof: first take the sums over consecutive disjoint \(g\)-blocks, a surjection \(\mathbf Z^w\to\mathbf Z^d\) with saturated kernel. On the resulting vector \(B\) apply \(B_{hj}+\cdots+B_{hj+h-1}\). Here \((h,d)=1\) so \(j\mapsto hj\) just permutes coordinates. If \(S\) is the cyclic shift on the \(d\) coordinates, the determinant of \(1+S+\cdots+S^{h-1}\) is \(h\): the constant eigenvalue is \(h\), and on other \(d\)-th roots the product of \((1-\zeta^h)/(1-\zeta)\) is 1 by permutation. The sum congruence gives a subgroup of index \(h\), so it is exactly the image. The repetition of a \(d\)-periodic vector into \(w\) coordinates is primitive. The kernel is the block-sum kernel, and the formula follows. Directly expanding two boxcars gives \(D_mD_n=D_{mn}\); taking \(m=2^k\) recovers THM-3804 packet by packet.

The two uses of the same gcd now have proofs, not just matching numbers: simultaneous transport **splits** one packet into \(g\) relative phases, while the integral boxcar **coalesces** \(g\) coordinates at a time and leaves a cyclic obstruction \(C_h\). For the complete board, take the direct sum across the marked packets; \(d_m=\sum_i w_i/\gcd(w_i,m)\).

### The complete fifteen-entry dictionary

\(N=\sum_i w_i\) is the sheet count of the original rational-cusp board, not the size of the torsion group. \(F_2=\#\operatorname{Fix}(T^2)\) is the original two-lap fixed-sheet count. The 2-clock product reads \(2F_2\) at lap two. The ordered pair \((d_2,d_3)\) is already injective on all fifteen. Each rank by itself fails; for example \(C_{12},D_8\) have the same \(N,d_2,R_2\), but their \(d_3\)'s are 12 and 32. The \(C_4,D_2\) pair has the same \(N,d_3\), and separates by \(d_2\). The pair \((N,F_2)\) is a separate complete dictionary, a useful control rather than a claim that the ranks are the unique coordinates.

| Mazur type | Rational cusp widths | \(N\) | \((d_2,d_3)\) | \((R_2,R_3)\) | \(F_2\) |
|---|---|---:|---:|---:|---:|
| C1 | 1 | 1 | (1, 1) | (1, 0) | 1 |
| C2 | 1, 2 | 3 | (2, 3) | (3, 1) | 3 |
| C3 | 1, 3 | 4 | (4, 2) | (2, 0) | 1 |
| C4 | 1, 1, 4 | 6 | (4, 6) | (4, 1) | 2 |
| C5 | 5, 5 | 10 | (10, 10) | (2, 0) | 0 |
| C6 | 1, 2, 3, 6 | 12 | (8, 6) | (6, 4) | 3 |
| C7 | 7, 7, 7 | 21 | (21, 21) | (3, 0) | 0 |
| C8 | 2, 4, 8, 8 | 22 | (11, 22) | (8, 4) | 2 |
| C9 | 9, 9, 9 | 27 | (27, 9) | (3, 0) | 0 |
| C10 | 5, 5, 10, 10 | 30 | (20, 30) | (6, 2) | 0 |
| C12 | 2, 6, 12, 12 | 32 | (16, 12) | (8, 10) | 2 |
| D2 | 2, 2, 2 | 6 | (3, 6) | (6, 3) | 6 |
| D4 | 2, 2, 4, 4 | 12 | (6, 12) | (8, 4) | 4 |
| D6 | 2, 2, 2, 6, 6, 6 | 24 | (12, 12) | (12, 12) | 6 |
| D8 | 8, 8, 8, 8 | 32 | (16, 32) | (8, 4) | 0 |

Example: \(C_8\) and \(D_8\) have the same largest width, four packets, four negative edge orbits, and the **same** pair of transported minimum defects \((8,4)\); the ranks are \((11,22)\) and \((16,32)\). Conversely \(C_{12}\) and \(D_8\) have the same original count, same dyadic rank and obstruction count, so just comparing dyadic images with dyadic minimum defects cannot resolve the difference. These are distinct failures of coarse complexity measures.

### All mixed clocks recover the packet data; prime-by-prime ranks may not

Let \(L=\operatorname{lcm}_i w_i\) and \(A_d=\sum_{i:d\mid w_i}w_i\). On divisors \(m\mid L\) use the convolution identity
\[
 d_m=\sum_{d\mid m}\eta(d) A_d,\qquad
 \eta=\mu*(n\mapsto 1/n).
\]
It follows by expanding \(1/\gcd(m,w)\). Since \(\eta(p^a)=p^{-a}-p^{-(a-1)}\ne0\), \(\eta(d)\) is always nonzero. Möbius inversion gives \(A_d\), and descending inversion of \(A_d=\sum_{w:\ d\mid w}w\,m_w\) gives each width multiplicity \(m_w\). Thus the mixed rank family gives complete packet data when you use all clocks (one can take a common multiple of the widths when comparing any two finite profiles).

The profiles \((1,1,1,1,1,1,6)\) and \((2,2,2,3,3)\) have the same ranks at every prime power: both have total weight 12, and weights divisible by 2 or by 3 each sum to 6, with no higher valuations. At the mixed clock 6 their ranks are **7 and 5**. This is a strict version of the old slack/phase lesson: even knowing every separate prime-axis rank need not give the joint overlap. It is also an integral counterpart to the intersection term in tournament circuit packing. Neither statement identifies a divisibility clock with a directed circuit.

## 4. What carries over to the arithmetic project

Keep the marked incidence instead of collapsing everything to two scores. The useful dictionary has four columns: open sheets, recurrent widths, integral rank/cokernel, and the incidence of relation orbits. The first two are the cusp-inspired axes. The last two explain how local counts of comparable size can conceal different obstructions. A specific missing object is a physical space-time refinement of Rule 30 that maps to both the old protected slack face and the marked phase and retains mixed incidence. The inverse word construction supplies that refinement for a spatial block, but does not show it exists for the centered temporal trace. On the arithmetic side none of the rank or return data replaces the global non-density estimates for the Fueter–Pólya pencil.
