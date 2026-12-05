# Overnight pass 3: a two-step ternary tournament gate, and an exact selector obstruction

This applies the [single-seam polygon count](README.md), the [constant +2 protected offset](../chanpak_single_arc_offset_fork_20261205/README.md), and the [two-gap mixed correction](../chanpak_fano_ferrers_gain_triangle_20261205/README.md) to the shared signed starting heights from the [Fermat meeting theorem](SIGNED-FERMAT-MEETING.md). All constructed objects are finite digraphs. Numerical values and the small-board census have a [replay](ternary-seam-replay.js).

## 1. Separate the marked path skeleton from its transitive runs

Take a fixed tournament and replace a marked vertex \(v\) by a transitive chain of \(k\) sites, all with the old comparisons to the outside. In a Hamiltonian path, collapse every maximal string of chain sites to a single occurrence of the mark. The resulting skeleton uses every old unmarked vertex once and \(r\ge1\) occurrences of the mark, never consecutive. Its successive arcs must all be legal on the old board. To restore it, assign the \(k\) sites surjectively to the \(r\) distinguishable runs and read each run in transitive order. Thus
\[
H(k)=\sum_{r\ge1}c_r\,r!\,{k\brace r},
\]
where \(c_r\) is the number of skeletons with \(r\) occurrences. In particular \(c_1\) is the original Hamiltonian count. At least two outside sites are required between consecutive occurrences of the mark, so with five outside vertices \(r\le3\). The three basis functions are \(1,\ 2^k-2,\ 3^k-3\cdot2^k+3\), for \(k\ge1\).

The middle \(r-1\) excursions within a skeleton can be permuted freely: each one starts at and returns to the same mark, and distinct excursions use disjoint outside vertices. In particular \((r-1)!\mid c_r\). A single mark can genuinely carry a ternary term without the earlier transitive-prefix assumptions; its three run channels are integer route counts, not just state bits.

## 2. Two +2 switches on the same roster; reversing the order loses height

For a six-site tournament record the outgoing neighbor masks in label order \(0,\ldots,5\), bit \(j\) for an arc to \(j\). Expand mark 0. Toggle ordinary arcs \(\{1,3\}\) (bit \(a\)) and \(\{2,4\}\) (bit \(b\)).
 
| \(ab\) | Outgoing masks | \((c_1,c_2,c_3)\) | Count |
|---|---|---|---|
| 00 | 20,57,2,5,12,29 | 27,21,4 | \(4\cdot3^k+9\cdot2^k-3\) |
| 10 | 20,49,2,7,12,29 | 29,21,4 | \(4\cdot3^k+9\cdot2^k-1\) |
| 11 | 20,49,18,7,8,29 | 31,21,4 | \(4\cdot3^k+9\cdot2^k+1\) |
| 01 | 20,57,18,5,8,29 | 23,18,4 | \(4\cdot3^k+6\cdot2^k-1\) |

Thus for every \(k\ge1\), \(00\to10\to11\) gives two successive actual +2 arc moves with both growth channels unchanged. The opposite order goes down first; the square's mixed correction is \(3\cdot2^k\). This is exact for arbitrarily large heights, but only along the displayed sequence. The total at 11 is divisible by 7 exactly when \(k\equiv0,4\bmod6\); e.g. \(465\to467\to469=7\cdot67\) and \(3489\to3491\to3493=7\cdot499\).

A second pair of boards, masks \((40,49,3,6,13,28)\) and \((40,49,3,38,13,20)\), toggles \(\{3,5\}\) and has profiles \((43,45,12)\), \((45,45,12)\). It realizes
\[
12\cdot3^k+9\cdot2^k-11 \quad\longrightarrow\quad 12\cdot3^k+9\cdot2^k-9.
\]
The lower endpoint is divisible by 7 exactly when \(k\equiv2,3\bmod6\), beginning \(133=7\cdot19\to135\) at \(k=2\). It is a septuple rail, not a guarantee that the quotient is prime. The replay independently checks the formulas by path subset DP up to \(k=8\).

For completeness, exhaust all labeled cores with one fixed mark, and count each arc pair once without direction. Require a nonzero third channel and preserve the second and third channels. At order 5 there are 24 nonzero switches, all of size 4. At order 6 there are 960 of size 2, 720 of size 4, and 240 of size 6. This certifies minimal core size six in this one-mark, active-three-run model for the protected +2 effect. It is not a general tournament minimality statement.

## 3. A finite atlas of linear-gap templates cannot realize the Collatz meeting rail

**Theorem.** Fix finitely many tournament templates. In each template, fix its outside core and replace any fixed subset of its vertices by transitive chains of lengths \(a_i k+b_i\), with integer \(a_i\ge0,b_i\) and positive length for all sufficiently large \(k\). Require the expanded marks to induce a transitive tournament. No such finite atlas realizes \((3^k+1)/2\) at its same parameter \(k\) for infinitely many \(k\). In particular not at infinitely many \(k=2^j\).

**Proof.** Retain all mark-run occurrences as before. For any fixed core there are finitely many skeletons even with more than one expanded vertex. Indeed, for each pair of distinct expanded marks only one direction of edge exists. If arbitrary lengths allowed infinitely many runs, paths could alternate through a directed cycle of expanded marks indefinitely. In that case the finiteness argument does not apply. We therefore require that the **subtournament induced by the expanded marks is transitive**, an assumption satisfied by a single expanded mark and by ordered gaps. Then between any two successive outside-core vertices the marks in a skeleton move strictly forward in their induced order; this bounds all skeleton lengths uniformly.

For each skeleton the count is a product of surjection numbers for its marks. Inclusion–exclusion expands these into a finite sum \(H(k)=\sum_{d\ge1}A_d d^k\) over positive integer bases. A term from mark \(i\) with a positive address \(h_i\) contributes \(h_i^{a_i k+b_i}\). When \(a_i>0\), any denominator prime of \(h_i^{b_i}\) divides the corresponding base \(h_i^{a_i}\); when \(a_i=0\), the length \(b_i\) is a fixed positive integer and contributes no denominator. Thus \(A_d\in\mathbb Z[1/d]\). Terms with \(h_i=0\) vanish for positive lengths. For equality to \((3^k+1)/2\) on an unbounded sequence, the difference of these exponential sums must be identically zero: otherwise its largest base with nonzero coefficient controls the sign eventually. In particular \(A_3=1/2\), which is not in \(\mathbb Z[1/3]\). The same holds for a finite atlas by pigeonhole. \(\square\)

The theorem concerns aligned parameters and fixed ordered expansion sites. It does not rule out different parameter selectors, unbounded new cores, cyclic graphs of growing marks, or the existence of a tournament at any particular \(Y_k\). The explicit good gates demonstrate that even exact simultaneous \(2^k\) and \(3^k\) channels plus a freely repeatable local +2 do not by themselves give the missing absolute-height selector.

## 4. A separate width test for a bounded number of backward arcs

For one additional test, suppose an order of the vertices has at most \(b\) backward arcs. A tournament's strong components are totally ordered, and Hamiltonian path counts multiply across them. Delete all singleton components; this preserves the count and cannot create backward arcs. If \(H\le X\), [Busch's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3) \(5^{(n-1)/3}\) for each strong component of order \(n\ge3\) bounds the number of remaining vertices by \((9/2)\log_5 X\). Pad back up to \(N=\lceil(9/2)\log_5 X\rceil\) with forward singletons, which cannot change \(H\). Listing the positions of the at most \(b\) backward arcs now encodes the height with at most \(\sum_{j\le b}\binom{\binom N2}{j}\) descriptions. Consequently any fixed number of reversals from a transitive order yields only \(O_b((\log X)^{2b})\) heights up to \(X\). Even \(b\le(1/2-\varepsilon)\log X/\log\log X\) gives zero density, by the crude bound \((b+1)N^{2b}\). This counts heights, not minimum reversal distance between arbitrary nontransitive cores.

## Overnight synthesis

The viable bridge is a marked route retaining absolute information: relative permutations in the [Moore square lemma](MOORE-SQUARE-RETURNS.md), exact signed labels and denomination in the [Collatz meeting](SIGNED-FERMAT-MEETING.md), and all run channels here. An odd-only view misses \(F_5\) compositeness; a finite modular view misses integer Collatz return; a fixed ordered-gap atlas misses the aligned tournament selector. These are falsified proof transfers, not counterexamples to the original conjectures. The positive 7-lane constructions are exact, and the mixed \(2^k,3^k\) gate and its square can be reused with a genuinely adaptive height mechanism.
