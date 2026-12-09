# Currying the ternary address: a digit, a move, or a sheet?

A curried address is not just a string representing an output. It is an ordered family of operators together with their legal domains, a way to feed the intermediate object into the next operator, and a rule for when two resulting descriptions are the same. Distinguish **independent prime coordinates**, **a physical path of moves**, and **the fiber over a fixed object**.

## Euler coordinates: three choices commute because their ports are disjoint

For \(\Re s>1\), expand each prime exponent in base 3:
\[
\zeta(s)=\prod_p\prod_{j\ge0}(1+p^{-3^j s}+p^{-2\cdot3^j s}).
\]
On a prime coordinate, \(\prod_{j<J}(1+z^{3^j}+z^{2\cdot3^j})=(1-z^{3^J})/(1-z)\). Thus the same identity is formal at the level of unique factorization with finite support, and the analytic multiplication rearranges absolutely. Curry a digit as \(p\mapsto(j\mapsto(d\mapsto(n\mapsto np^{d3^j})))\), with a named site \((p,j)\) used once. Changing the order of distinct sites is harmless; changing the state of an already used site invokes a carry. Padding high zeroes is gauge, not a new integer. The odd Euler product drops the \(p=2\) coordinate; multiplication-by-3 or -7 rails fix all other coordinates.

## Zeckendorf: an actual ternary grammar, with unequal tolls

Read binary words with no adjacent ones. The ordinary blocks are \(0\) and \(10\), with an optional last \(1\). Curry the next block **conditional on the present block being \(10\)**. Replace \(10\) by its two complete continuations \(100\) and \(1010\), leaving \(0\) alone. The new prefix code is \(\{0,100,1010\}\), with final residues \(\{\epsilon,1,10,101\}\). Every legal finite word has exactly one greedy parsing. The three children add \(1,3,4\) columns to the Ferrers tape, not a common width. The exact counting identity is
\[
\frac{1+x+x^2+x^3}{1-x-x^3-x^4}=\frac{1+x}{1-x-x^2}.
\]
Each side counts the same legally terminated words. The pole, and hence golden growth per column, is untouched because \(1-x-x^3-x^4=(1+x^2)(1-x-x^2)\). This is a genuine three-way recoding of an existing representation, not an independent full ternary-alphabet representation at fixed size.

## Collatz: the physical words are free, but do not commute

Use accelerated odd branches \(f_a(x)=(3x+1)/2^a\), \(a\ge1\), as affine functions before imposing branch legality. For the chronological word \(w=(a_1,\dots,a_b)\), put \(S_j=a_1+\cdots+a_j\). Its affine formula is
\[
f_w(x)=\frac{3^b x+C_w}{2^{S_b}},\qquad C_w=\sum_{j=0}^{b-1}3^{b-1-j}2^{S_j}.
\]
The affine map determines the word. Its slope determines \(b,S_b\), and after peeling off the first \(j\) terms of \(C_w\), the remaining valuation at 2 is exactly \(S_j\) for \(0\le j<b\). Inductively recover all the exponents, including the final one from the slope. For two words of the same length that first differ before the final exponent, the valuation of their numerator difference is the smaller first differing partial sum. The reason is that the earlier terms agree and each remaining tail has exactly one term with its minimum valuation.

Every nonempty word has nonunit slope. Two such affine maps commute exactly when they have the same fixed point. Freeness then implies that two words fixing the same point are powers of a unique primitive word: two strings that commute under concatenation are powers of a common string (strip the shorter prefix and induct). Thus the real or rational center cannot quietly identify two genuinely independent periodic words, although it can identify repetitions. At the rational fixed point the cyclically rotated maps give the other states; their numerators and denominators are odd, so their valuations are physically correct in \(\mathbb Z_2\). Positivity and ordinary integrality are still extra constraints.

### The CRT rule and a minimal, contracting inverse alphabet

For each word \(w\), legal odd starting integers are exactly one class mod \(2^{S_b+1}\). Solve \(3^b x+C_w\equiv2^{S_b}\pmod{2^{S_b+1}}\); its oddness and full divisibility force the intermediate odd quotients by peeling off the terms in the formula. The endpoint class is exactly one odd residue mod \(2\cdot3^b\) for starts across the signed integer lattice; the step \(x\mapsto x+2^{S_b+1}\) changes \(f_w(x)\) by \(2\cdot3^b\). The binary register sets legality, the ternary register sets landing, and every coprime-to-6 odd auxiliary clock is freely adjustable by CRT once the word is fixed. This is compatible with the [Bernstein–Lagarias binary conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf) but keeps the second endpoint as well.

The four exponents \(\{2,3,4,5\}\) reach **every unit terminal address in \(\mathbb Z_3\)** at every depth, with unit intermediates. For a target \(y\), choose even \(a\) if \(y\equiv1\bmod3\), odd \(a\) otherwise. Of the two choices, their powers of 2 differ by factor 4 mod 9, so at most one gives \(2^ay\equiv1\bmod9\); the other yields an integral unit predecessor \((2^ay-1)/3\). Iterate. Four fixed exponents are minimal for this property: there must be at least two of each parity, because the single available exponent on either rail would fail at \(y\equiv2^{-a}\bmod9\). For a positive odd integer \(y\) coprime to 3 this backwards selection is a genuine positive integer orbit segment, with strict increase (at \(y=1\) take exponent 4). There is no forward descent theorem for arbitrary starts here. At any depth the same four maps give address cylinders whose total measure on the unit group, counted with multiplicity, grows by \((4/3)^b\), not \(3^b\): each of the \(4^b\) contractions has relative measure \(3^{-b}\) on the unit group when only the first input is required to be a unit. These cylinders can overlap.

## Physical ternary tree versus physical ternary cover

[Berggren descent](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf) gives three universally legal children and one inverse parent for each nonroot primitive triple; words evaluate injectively **in order**, not in prime-site order. The middle generator \(B=(1,2,2;\,2,1,2;\,2,2,3)\) iterates \((3,4,5)\to(21,20,29)\to(119,120,169)\), literally the consecutive-leg rail of the [Pell matching](https://github.com/eliottcassidy2000/math/blob/445b3d949a13e7c092531eb8a5328a7ee2fa3b56/05-knowledge/results/consecutive_power_pivots_pell_matchings_and_parity_chords_20261209.md). The repeated middle letter gives one infinite address, while the actual even leg switches position at alternate steps relative to sorted legs.

For degree 2, Moore equality is exactly the odd cycles \(C_N\): the ring has \(2D+1\) vertices at diameter \(D\). The canonical connected cover \(C_{m3^{j+1}}\to C_{m3^j}\) is reduction of cyclic addresses. For fixed odd \(m\) coprime to 3, the inverse limit of **vertices** is \(\mathbb Z/m\times\mathbb Z_3\) by CRT, with translation by \((1,1)\). The three children are in each fiber; they do not add neighbors. Passing from \(m3^j\) to \(m3^{j+1}\) is one operation on the cycle size, not three. If one weights each cycle level by \((m3^j)^{-s}\), the local size factor is geometric \(1/(1-3^{-s})\). If one marks a lift of a *fixed* base vertex, there are \(3^j\) options at that level and the factor becomes \(1/(1-3^{1-s})\). These are different counts on the same tower. For the \(m=1\) rail, omit the degenerate first cycle or use its point only as a formal base address.

The [odd-sheet square-sum seam](https://github.com/eliottcassidy2000/math/blob/08555e2e788aeecd5c4007861bf79398f67cd552/05-knowledge/results/square_sum_odd_sheet_seam_and_chanpak_cube_selector_20261209.md) puts actual square-sum labels on those sparse covers. The [marked prefix model](https://github.com/eliottcassidy2000/math/blob/0d00dcfe8a470950526bbd80c3f4fd8693260960/05-knowledge/results/chanpak_vitali_triangle_localization_and_square_sum_four_rail_20261209.md) is stronger and has an actual address restriction: from the certified reset profile two histories cannot differ by \(46\cdot9^j\), although four valid histories fill a normalized arithmetic difference interval. Currying here means a letter supplies a **partial map on boundary states**. One must keep that state while composing, rather than falsely convert a difference of histories into one legal history. This gives a transferable criterion: test independence, order, and interface legality separately.
