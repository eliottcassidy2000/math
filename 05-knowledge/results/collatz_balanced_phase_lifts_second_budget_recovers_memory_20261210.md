# Balanced Collatz phase counts can still hide a two-branch memory

December 10, 2026. The [phase-resolved budget clock](collatz_phase_resolved_budget_clock_and_three_divisibility_plateau_20261210.md) and [Euler's complete-period memory quotient](https://app.slack.com/archives/C0CR5PHT4LR/p1796884410613479) use separately labeled phases. What if we merge some phases, or choose a set of allowed phases? At budget one there is an exact histogram criterion. It is **not sufficient** at budget two: moving just one allowed phase to the next congruent time can restore all \(a-2\) trits of branch-allowed starting information modulo \(3^a\).

## Exact criterion at budget one

Set \(L_a=2\cdot3^{a-1}\) and take a time window of length \(K=\operatorname{lcm}(d,L_a)\). Assign nonnegative position weights \(w_t\), periodic modulo \(d\) and not identically zero, for the unique position \(j\) allowed to be odd. Up to the final unit scale, the output is \(3x+2^j\bmod3^a\). Put \(G=\gcd(d,L_a)\) and let
\[
 S_u=\sum_{\substack{0\le t<d\\t\equiv u\ (G)}}w_t
 \qquad(u\bmod G).
\]
The unnormalized address weight at \(2^j\) is exactly \(S_{j\bmod G}\), by the Chinese remainder theorem on the time indices in one \(K\)-window. An initial phase merely rotates \(S\). Let \(D\) be the least period of this circular array and \(c=1+v_3(D)\). **The output distributions for starts \(x,y\) agree iff \(x\equiv y\pmod{3^{c-1}}\).**

Indeed address weights vanish on nonunits. On the units they are constant modulo \(3^u\) exactly when \(S\) is invariant under an exponent shift by \(L_u\), since powers of 2 parametrize the units and equal residues at depth \(u\) are the exponent cosets modulo \(L_u\). The smallest such \(u\ge1\) is \(1+v_3(D)\); the power of 2 causes no restriction since \(G\) has at most one factor of 2. The largest additive translation subgroup preserving the histogram is therefore \(3^c\mathbb Z/3^a\). Comparing starts translates the address by \(3(x-y)\), proving the assertion. Taking the \(w_t\) to be 0 or 1 handles arbitrary unions of marked phases. With a uniform starting residue, the mutual information is
\[
 (c-1)\log_2 3-H(\text{address mod }3^c\mid\text{address mod }3),
\]
where the histogram is normalized to a probability measure. Indeed translation by \(3X\) randomizes all lifts within the mod-3 classes, and the address histogram itself is uniform within its mod-\(3^c\) fibers. Thus number of distinct rows and how much information a random read conveys are separate.

## A single lift swap reveals memory only at budget two

For any \(a\ge3\), let \(L=L_a\), \(d=K=2L\), and compare two allowed phase sets
\[
 A_0=\{0,1,\ldots,L-1\},\qquad
 A_1=\bigl(A_0\setminus\{1\}\bigr)\cup\{L+1\}.
\]
Choose the odd positions uniformly among \(b\)-subsets of the allowed set, and put even branches elsewhere. At budget one both sets give the full unit histogram, one address each, so both erase the start exactly. Their projected histograms \(S\) agree: only the lift of exponent 1 has changed.

At budget two the unscaled address for \(i<j\) is \(3\cdot2^i+2^j\bmod3^a\), with starting term \(9x\). For \(A_0\) the distribution is invariant under addition of 9 by [the unphased fixed-budget identity](https://github.com/eliottcassidy2000/math/commit/99207f284caa2c69a764092b0d05c05fe6022930): the first \(L\) positions constitute a complete period and the second half is fixed even. On moving position 1 to \(L+1\), its order with position 0 does not change. Its order with every other old position \(j\ge2\) reverses. Put \(u=2^j\); the changed addresses are
\[
 6+u\ \longmapsto\ 3u+2,\qquad u\in(\mathbb Z/3^a)^\times\setminus\{1,2\}.
\]
If every unit \(u\) were included, both resulting histograms in this line would be invariant under addition of 9: \(6+u\) just permutes the units, and \(3u+2\) is uniform on each of the two mod-9 classes it hits. Removing \(u=2\) changes nothing in their difference, as both addresses are 8. Removing \(u=1\) leaves the non-invariant correction
\[
 \boxed{\delta_7-\delta_5}
\]
to the new-minus-old histogram, in addition to a histogram invariant under addition of 9.

For \(A_1\), therefore, distinct initial residues mod \(3^{a-2}\) give distinct two-odd distributions. Their exact total-variation distance is \(2/\binom{L}{2}\): a nonzero shift by a multiple of 9 moves both of the exceptional atoms, and the two atoms are in different mod-3 classes, so the four resulting signed terms never overlap. Congruent initial residues mod \(3^{a-2}\) still have identical distributions because each word's linear coefficient includes 9. The unit output scale is harmless (indeed \(2^{2L}=1\bmod3^a\)). At \(a=3\) this is a 36-step example, with distance \(2/153\).

Thus two phase schedules can agree on the entire phase histogram and erase the start perfectly at budget one, yet differ at budget two by an exact ordered-comparison defect. The second budget retains all algebraically available starting trits, but with a small total-variation signal. This is a finite symbolic statement; it does not assert that any deterministic Collatz orbit samples the allowed schedules.
