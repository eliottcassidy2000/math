# 998001: the missing block, the missing graph, and what digit cubes remember

**Results.** For every \(B=10^k\), the cube reciprocal \(1/(B-1)^3\) gives a cycle of \((B-1)^2\) distinct ordered adjacent block pairs. Its missing graph is an exact two-edit version of the binary Rule 30 amplitude stencil. For \(B=1000\) precisely one unordered pair is absent in both directions: \(\{332,665\}\). Both directions reappear at the other two alignments. The digit-cube readout retains the full period even mod 3; it collapses the missing graph to six missing score pairs and no missing eventual-basin pairs. [Arithmetic replay](replay.js) and [context replay](context_replay.js) reproduce the finite claims. The companion [spectral note](SPECTRAL.md) proves the binary seam's entropy loss and its second-order logarithmic correction.

Inputs from the archive: [decimal repunit synchronization](../decimal_2047_dual_repunit_20261208/README.md), [the digit-cube ternary gates](../digit_cube_ternary_gates_two_step_20261208/README.md), [all-base modular digit-power mixing](../all_base_digit_powers_modular_mixing_and_basins_20261208.md), [the signed digit moments](../parity_dual_cube_digits_singer_13_26_20261204/README.md), [Kaprekar's physical tournament shelf](../chanpak_kaprekar_decimal_20261123/DECIMAL-SHELF.md), [Rule 30 and the cusp clocks](../rule30_mazur_cusp_clocks_20261209/README.md), and [the Ferrers floor carry](../zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md). The classical square decimal is discussed by [Chris Sangwin, Crux Mathematicorum, pp. 282–283](https://cms.math.ca/wp-content/uploads/2025/07/Wholeissue_51_6.pdf#page=28); the nine positive cubic attractors are from [Grundman–Teeple, Theorem 3](https://www.fq.math.ca/Scanned/39-5/grundman.pdf). We use three distinct operations: raising the denominator to a power, reading the resulting digit sequence, and applying the sum of decimal digit cubes to each block.

## 1. All exponents, all aligned window sizes

Let \(B=10^k\), \(M=B-1\), and \(N=M^{e-1}\), \(e\ge2\). The order of \(B\) modulo \(M^e\) is \(N\). For every prime \(p\mid M\), \(p\) is odd and LTE gives \(v_p(B^n-1)=v_p(M)+v_p(n)\); hence \(M^e\mid B^n-1\) iff \(N\mid n\). The order of 10 modulo \(M^e\) is \(kN\): its order modulo \(M\) is \(k\), so write its return time as \(kn\) and apply the block formula. The remainders for the \(N\) aligned starting positions are precisely \(1+Mj\), \(0\le j<N\), in some order. At offset \(s=0,\ldots,k-1\) decimal places within the block they are \(10^s+Mj\). All \(k\) sets are disjoint.

For \(L\) consecutive whole blocks, encode their concatenation as an integer in \([0,X)\), \(X=B^L\). At offset \(s\) the codes encountered over a full period are
\[
 \left\lfloor\frac{X(j+\delta_s)}N\right\rfloor,\qquad
 j=0,\ldots,N-1,\qquad \delta_s=10^s/M .
\]
In particular there are exactly \(\min(X,N)\) distinct codes at *each* offset. If \(X\ge N\), the grid step is at least one and every observed code occurs once. If \(X\le N\), the differences between consecutive sorted codes are at most one and the first and last codes are 0 and \(X-1\). The count at code \(d\) is exactly
\[
 \left\lceil\frac{(d+1)N}X-\delta_s\right\rceil
 -\left\lceil\frac{dN}X-\delta_s\right\rceil .
\]
No assumption of random digits or de Bruijn behavior is needed. This is perfect near-uniformity for consecutive windows at each alignment, despite a modular successor. In fact a window of minimal length \(\lceil\log_B N\rceil\) determines the phase: recover its unique \(j\) from the lower ceiling and advance \(j\mapsto Bj+10^s\bmod N\). Shorter contexts cannot determine the next block, since the number of distinct codes strictly increases on adding one block until saturation. This is a block analogue of asking how much context a Rule 30 readout needs, not a result about its temporal trace.

**Same unit defect, opposite seam.** At offset zero and \(L=1\) the histogram is:
- \(e\) even: \(N=Bq-1\); all \(B\) symbols occur \(q\) times except \(B-2\), with \(q-1\).
- \(e\) odd: \(N=Bq+1\); all symbols occur \(q\) times except 1, with \(q+1\).

Indeed \(N\equiv(-1)^{e-1}\bmod B\). In the odd case the ceiling \(\lceil d/B-1/M\rceil\) changes from 0 to 1 at \(d=2\); in the even case \(\lceil-d/B-1/M\rceil\) changes from 0 to \(-1\) at \(d=B-1\). Thus the missing \(998\) of the square and the excess \(001\) of the cube are complementary boundaries: replace each digit \(d\) by \(9-d\). An observable odd under this complement gets the **same** unit signed correction in both cases after subtracting the uniform background. For the square the aligned order is actually \(0,1,\ldots,B-3,B-1\), since the \(n\)-th remainder is \(1+nM\) for \(0\le n<M\). Its missing aligned codes at offsets \(0,1,\ldots,k-1\) are \(B-1-10^s\), so at \(k=3\) the three patches omit respectively \(998,989,899\).

**Physical carry behind the cube.** Write \(n=a+Mb\), \(0\le a,b<M\). Then
\[
 B^n \equiv 1+Ma+M^2c\pmod{M^3},
 \qquad c=b+\binom a2\pmod M.
\]
Because \(M\) is odd, reducing \(n\) to \(a\) in the binomial coefficient is legitimate. This is a triangular shear with explicit inverse. The next printed block is
\[
 c+\mathbf1_{\{a+c\ge M\ \text{or}\ (a,c)=(M-1,0)\}}.
\]
Apply the floor to \(B(1+Ma+M^2c)/M^3\) to see the extra corner. Every \(a\) row has all \(M\) values of \(c\) once over the \(M\) successive laps. At \(B=1000\), \(M=27\cdot37\): the block period is \(M^2=998001\), with independent CRT widths \(3^6\) and \(37^2\). The literal denominator is \(M^3=997002999\), and the minimal decimal period is **2,994,003 digits**. The first blocks start \(000,000,001,003,006,010,015\). For mental arithmetic the cube itself has base-\(B\) blocks \((B-3)|2|(B-1)\), from \((B-1)^3=(B-3)B^2+2B+(B-1)\).

## 2. The cube's missing pairs are a two-edit binary graph

Use \(L=2\) and \(N=M^2\). There are \(B^2-N=2B-1\) missing ordered pairs, and the observed pairs occur exactly once. Let \(H=B/2\). At the aligned offset, the \(t\)-th missing integer code \(Bi+j\) is
\[
 k_t=\left\lceil \frac{B^2}{2B-1}\left(t-\frac1M\right)\right\rceil-1
     =Ht+\left\lfloor\frac{t-2}{4}\right\rfloor-\mathbf1_{t=2,6},
 \qquad 1\le t\le 2B-1.
\]
For the first equality, rewrite the cumulative grid count at \(x\) as \(x-\lfloor(2B-1)x/B^2+1/M\rfloor\): every jump of the subtracted floor is one missing code. For the second equality expand the argument into \(Ht+(t-2)/4+[t-6-4/M]/[4(2B-1)]\). The last term lies strictly between \(-1/4\) and \(1/4\) and is negative exactly at \(t\le6\). Thus it alters the fractional-part computation only at \(t=2,6\).

Splitting odd and even \(t\) gives this clean graph theorem. Start with each row \(i\) missing the two columns congruent to \(\lfloor(i-1)/2\rfloor\bmod H\). **Delete** the missing edge \(1\to0\) and **redirect** the missing edge \(3\to1\) to \(3\to0\). That gives exactly the observed missing graph; row zero's usual pair is \(H-1,B-1\).

Transpose the graph and relabel a state \(j\) by \(j+1\bmod B\). The baseline arcs become \(x\to 2x,2x+1\bmod B\), the same binary append stencil whose amplitude operator in the repo is \((D_2 A)_x=A_{2x}+A_{2x+1}\). The two edits become remove \(1\to2\), replace \(2\to4\) by \(1\to4\). The perturbed operator is **literally** \(D_2-E_{1,2}-E_{2,4}+E_{1,4}\), using row-source adjacency. This is the bridge to the prior Rule 30 Smith law, not an identification of the reciprocal orbit with the Rule 30 center column. Its Smith form is \(H+2\) ones and \(H-2\) zeros. Proof: all baseline paired rows \(e_{2j}+e_{2j+1}\) still occur, via the untouched copy at \(x+H\) when appropriate. The excess row differences \(e_4-e_2,-e_4\) add precisely the basis vectors \(e_2,e_4\) to their row lattice. This splits two pair blocks independently and is saturated. At \(B=1000\) the ranks are 500 before marking the seam and **502** after.

**Tournament seam.** The only unordered pair of *distinct* labels whose two directions are missing is
\[
 a=(B-4)/3=3R-1,\qquad b=(2B-5)/3=6R-1,\qquad R=(B-1)/9.
\]
To see this, for \(0<i<j\) the absent upward arrow must be \(j=H+\lfloor(i-1)/2\rfloor\); the reverse forces \(i=\lfloor(j-1)/2\rfloor\) because \(j\ge H\) is outside the exceptional low rows. Thus \(j-2i\) is 1 or 2. If \(B=6h+4\), substitution of \(i=2r\) forces \(r=h\), while \(i=2r+1\) is impossible modulo 3. Neither of row zero's absent arrows comes back. The two missing loops are \(B-2,B-1\), by solving \(i=H+\lfloor(i-1)/2\rfloor\). So among unordered distinct pairs, exactly \(2B-5\) have one direction forced and one has neither. A labeled tournament selected to use observed edges must make at least one unsupported choice, and that lower bound is achieved. It gives \(2^{\binom B2-2B+5}\) nearest boards with this scoring convention; this is an orientation count, not a Hamiltonian-path count. Removing either endpoint eliminates the unavoidable conflict.

**Unmark the boundary and it comes back.** More generally for \(k\ge2,\ 2\le e\le10\), put \(X=B^{e-1}\), \(D=X-(B-1)^{e-1}\), and \(\alpha=X/D\). The \(D\) holes at offset \(s\) are \(\lceil\alpha(t-\delta_s)\rceil-1\), \(1\le t\le D\). For different offsets the same \(t\) shifts by at least \(9\alpha/M>1\) since \(\alpha\ge B/(e-1)\). Distinct \(t\)'s are separated by at least \(\alpha(1-(B/10-1)/M)>1\) even after changing offsets. Hence all \(k\) hole sets are disjoint: **every length-\(k(e-1)\) decimal string occurs exactly \(k\) or \(k-1\) times in the full minimal decimal period**. At \(B=1000,e=3\), the strings 332665 and 665332 both occur, each twice, just never across two aligned three-digit blocks. The zero-based decimal starts are 2,839,130 and 2,928,769 for 332665, and 598,402 and 958,043 for 665332. This is an exact comparison of charts: forgetting the phase removes the obstruction.


**The bound \(e\le10\) is the sharp first phase wall.** Put \(e=11\), \(k\ge2\), \(X=B^{10}\), \(D=X-M^{10}\). At offsets 0 and 1 the argument shift is \(\Delta=9X/(DM)<1\). Indeed \(D/X\ge 10/B-45/B^2>9/(B-1)\) for \(B\ge100\) (the first inequality is the two-term binomial bound). Different \(t\)'s still cannot collide, since \(\alpha>B/10\) and the whole offset range is below \(1/10\). Every other offset pair has argument difference greater than one at equal \(t\). For offsets 0 and 1 the exact shared-hole count is
\[
 D-\frac{9(X-1)}{M}>0.
\]
To prove the count, for each \(t\) the two ceilings either agree or differ by one. The remainders of \(Xt\bmod D\) exhaust \(0,\ldots,D-1\) since \(\gcd(X,D)=1\). For real \(c\), the sum of \(\lceil(r-c)/D\rceil\) over these \(r\) equals \(D-1-\lfloor c\rfloor\), by translation by a multiple of \(D\) and then counting the positive \(r-c\). Thus the total number of unequal ceilings is \(\lfloor10X/M\rfloor-\lfloor X/M\rfloor=9(X-1)/M\). At \(k=2\) these shared holes are truly absent at both decimal alignments. At larger \(k\) they are absent at exactly the first two phases. So the first failure of disjointness is a real change of the decimal chart overlap, not a loose bound on the preceding proof.

## 3. Cubing the digits is a quotient of the decimal walk, not the walk itself

Write \(C(x)=\sum d^3\) over the padded decimal digits of block \(x\). Write \(A(x)\) for its eventual attractor, identified by the smallest member of the cycle. Include 0 as a special fixed label when considering the zero block. In any histogram the exceptional correction is preserved under the score or basin pushforward: the square loses exactly the score/basin of \(B-2\); the cube gives \(B-2\) copies of the ordinary histogram plus one extra score/basin of 1. The cube is **not** biased toward the attractor \(C(998)\); it has a unique unit excess at \(001\).

For \(B=1000\) the exact counts of block positions are:

| Attractor | Plain 000–999 | \(1/999^2\), aligned | \(1/999^3\), aligned |
|---|---:|---:|---:|
| 0 | 1 | 1 | 998 |
| 1 | 9 | 9 | 8983 |
| 55 | 66 | 66 | 65868 |
| 136 | 9 | 9 | 8982 |
| 153 | 333 | 333 | 332334 |
| 160 | 51 | 51 | 50898 |
| 370 | 174 | 174 | 173652 |
| 371 | 303 | 302 | 302394 |
| 407 | 30 | 30 | 29940 |
| 919 | 24 | 24 | 23952 |

The omitted square label goes \(998\to1970\to1073\to371\). Its cube-pair cousins give \(C(332)=62\) and \(C(665)=557\), and both reach 371 (their orbits merge already at 134). For every \(k\), the mutually absent pair consists of decimal blocks \(33\ldots32\) and \(66\ldots65\), so they are on the same mod-3 rail. Their first digit-cube scores are \(27k-19\) and \(216k-91\); don't infer identical basins for all \(k\). Their first padded Kaprekar image is always identical: sorting a string of \(k-1\) copies of \(d\) and one of \(d-1\) and subtracting gives \(10^{k-1}-1\), independent of \(d\). At \(k=3\) the shared value is 099 and both reach 495. This connects the older decimal Kaprekar lane to the **particular** pair removed by the reciprocal, not all missing arcs.

**Only six missing adjacent score pairs at \(k=3\).** The in- and out-hole degrees are at most two: the out count follows from the formula, and in count equals out count because the observed distinct pairs are an Eulerian cyclic word. Thus to lose an entire rectangle of blocks at two given cube scores, both score fibers must have size at most two. For \(k\ge3\) every nonconstant decimal multiset has at least \(k\) permutations, so the only small fibers are *singleton* constant blocks. Test the missing-pair formula on repeated digits \(dR\). With \(R\) odd and \(H=(9R+1)/2\), the low column of any positive constant row is not a multiple of \(R\); separately row zero misses \(9R\) by its second hole. For an odd \(d\), the high column is \((d+9)R/2\); for even positive \(d\), neither column is a multiple of \(R\). Thus the only candidates on constant digits are
\[
 (0,9),(1,5),(3,6),(5,7),(7,8),(9,9).
\]
A digit \(d\) leaves the singleton regime at the least length \(k\) admitting a nonconstant representation of \(k d^3\) by \(k\) decimal cubes. For \(d=1,\ldots,8\) the thresholds are \(8,7,5,6,5,4,7,10\). The replay gives a finite exact dynamic program: look only at digit strings without \(d\), since any occurrence of \(d\) can be dropped in a minimal witness, and once found pad by \(d\) at larger \(k\). The extreme digits 0,9 always stay singleton. The six candidate pairs are therefore all missing at length three (scores are \(k d^3\) at the endpoints); five at length four, three at lengths five and six, and only \((0,9),(9,9)\) at length seven and above. By contrast **no ordered pair of eventual basin labels is missing** for \(k\ge3\), including a zero loop. All positive basin classes have at least three distinct blocks already at \(k=3\) and leading zero padding preserves them. This is transition coverage along the reciprocal, not the two-step dynamics of iterating \(C\).

There is a literal mod-3 pair count too. For \(B=6h+4\), the hole matrix on residues of the ordered blocks, hence also of their cube scores, is
\[
 \begin{pmatrix}
 h+3&2h+1&h\\
 2h&h&h+1\\
 h+1&h&2h+1
 \end{pmatrix}.
\]
Group the baseline rows in periods of six, then apply the two edits. Subtract this matrix from the outer product of the block residue counts \((2h+2,2h+1,2h+1)\) to get the exact adjacent ternary matrix of the cube reciprocal. This contrasts with the prior one-step mod-3 dynamics, which never leaves its own rail.

## 4. Compression changes decoding cost but not the period

The aligned ternary code \(x\bmod3\), equivalently \(C(x)\bmod3\), has the **full** block period \(M^{e-1}\) for every \(e\). The numbers of labels 1 and 2 differ by exactly one, because both residue classes have \(M/3\) blocks and the one exceptional histogram entry lies in one of them. A proper period would make all label counts multiples of the number of repeats. The exact cube score code and the basin code also have full period: count the zero label (only block 0) and the one exceptional label, giving relatively prime counts. At \(k=3,e=3\) even the single binary test \(C(x)=1\) keeps the full period, because its occurrence count is \(3\cdot998+1=2995\) and \(\gcd(2995,998001)=1\).

There is a family of exact near-coincidences. Shift the cube word by \(sM\) blocks with \(s\) a positive multiple of 3 and \(s\le M/2\). This fixes \(a\) and adds \(s\bmod M\) to \(c\), which does not change \(c\bmod3\). A ternary mismatch occurs only when the carry indicator changes. For \(1\le a\le M-2\) its true set is a cyclic tail interval of size \(a\), yielding \(2\min(s,a,M-a)\) mismatches on that row. The rows \(a=0,M-1\) contribute zero; the latter would contribute two without the exceptional corner. Summing gives **\(2(s(M-s)-1)\) mismatches**. In particular the shift \(3M=2997\) disagrees at only 5974 of the 998001 positions.

The companion context replay finds exact minimum windows that determine the *next symbol* at \(B=1000,e=3\), counting aligned blocks:

| Readout | Minimum window | Longest collision starts, zero-based |
|---|---:|---|
| Raw three-digit block | 2 | any repeated single symbol with different continuations |
| Block modulo 3 | 12651 | 296380, 299377 |
| Bit \(C(x)=1\) | 5876 | 823129, 712314 |

For the ternary witness the two histories agree for 12650 symbols, and the next raw blocks are 657 and 661, so the next residues are different. For the binary witness the next raw blocks are 705 and 001. These are finite exact claims, not lower bounds on general computation or statements about randomness. Equality of cyclic factors is certified by exact integer names of successively doubled factors; see the context replay.

## 5. Mental arithmetic and a physical count check

- If \(1\le x\le B\), \(x(B-1)=(x-1)B+(B-x)\). The two displayed blocks are decimal digit complements. For any block \(x\), with digits \(d_i\), center at \(u_i=2d_i-9\). Then \(C(x)+C(B-1-x)=(729k+27\sum u_i^2)/4\), whereas the difference is \((243\sum u_i+\sum u_i^3)/4\). So the reflected third moment splits into an even quadratic read and an odd cubic/linear read. This is a concrete complement chart for the earlier digit-moment work.
- \(C(998001)=1971\); \(C(997002999)=3996\). More generally \(C((10^k-1)^2)=729k-216\) and \(C((10^k-1)^3)=1458k-378\). Both are positive multiples of 3, hence both reach 153. These are readings of the integers; they do not describe the reciprocal's sequence.
- A strong 9-vertex tournament with outgoing row masks \(182,332,248,225,74,210,1,82,253\) has 999 Hamiltonian paths, checked by exact subset DP. An ordered join of two copies has \(999^2=998001\) paths; that join is not strong. This gives a literal finite tournament count equal to the reciprocal's block period, separate from the near-de Bruijn comparison board and not a new Chan–Pak interval result.

The reusable distinction is between **period width**, **what a digit chart sees**, and **which relations the chart loses**. The cubic reciprocal makes each of the three measurable on the same carrier, and the seam is small enough to transport explicitly between decimal carries, a binary amplitude stencil, a tournament constraint and a digit-cube quotient.


## Proof-transfer continuation

[The 998001 workshop](../decimal_998001_proof_transfer_workshop_20261209/README.md) constructs the two reflected cube totals with a finite residue atlas, computes their quadratic and linear counting terms, and combines a sharp forbidden-suffix count with interchangeable digit blocks. It also gives the sparse graph at an old-lap lag and the exact count on the dominant boundary strip.
