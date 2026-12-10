# Three singleton views give two multiplicative rails of strong path counts

December 10, 2026. The [six-mark census](harmonic_six_descended_tournament_hamilton_path_spectrum_20261210.md) and the [eight-mark continuation](https://app.slack.com/archives/C0CR5PHT4LR/p1796880477761459) both have two path totals determined by the three singleton viewpoints. In fact an arbitrary substituted tournament gives two closed formulas, and the two underlying statistics multiply exactly.

For a nonempty tournament \(B\), let \(H(B)\) count directed Hamiltonian paths, \(L(B)\) count ordered covers by two **nonempty** directed paths, and \(F(B)=L(B)+2H(B)\) count ordered two-path covers allowing one empty path. Insert \(B\) as a homogeneous block replacing a vertex of a strong four-vertex tournament; the three other vertices remain singletons. The output is strong even if \(B\) is not, because vertices in the block can route through a cycle of the strong quotient. Its Hamiltonian count is
\[
 H_{\mathrm{triangle}}=H(B)+2F(B),\qquad
 H_{\mathrm{transitive}}=3F(B)-H(B),
\]
according as the other three vertices are cyclic or transitive.

A spanning path cannot contain a block–singleton–block pattern: that singleton would have to point in both directions relative to the block. Thus with just three singletons there are at most two block runs. The one-run paths give \(5H(B)\), since the strong four-site quotient has five Hamiltonian paths. For two runs there are \(L(B)\) ways to fill the internal portions, times the number of admissible placements:

* With singleton cycle \(x\to y\to z\to x\), take the block \(A\) to beat just \(x\) after conversing if needed. The placements are \(A,x,y,z,A\) and \(z,A,x,y,A\), giving \(2L(B)\).
* With singletons \(x\to y\to z\) and \(x\to z\), strong connectivity forces \(z\to A\to x\). Converse and rename to take \(A\to y\). The placements are \(A,x,y,z,A\), \(A,x,z,A,y\), and \(A,y,z,A,x\), giving \(3L(B)\).

Substitution of \(L=F-2H\) gives the claimed counts.

## Exact ordered composition

Under ordered sum \(B\oplus C\) every cross arc is from \(B\) to \(C\). A spanning path visits all of \(B\) then all of \(C\), so \(H\) multiplies. In either member of an ordered two-path cover, all \(B\) vertices likewise precede all \(C\) vertices. Restricting a cover on the sum gives two independent covers allowing empty paths; conversely concatenate corresponding paths. Thus
\[
 (H,F)(B\oplus C)=(H(B)H(C),\,F(B)F(C)).
\]
The empty-path readings are exactly the information required to make this multiplication work.

For a transitive block of size \(n\), \(H=1,F=2^n\): split the vertices arbitrarily into two increasing paths. Consequently \(2^{n+1}+1\) and \(3\cdot2^n-1\) are strong path counts on \(n+3\) vertices. At \(n=3\) this gives 17 and 23 on six vertices. The directed triple has \((H,F)=(3,12)\), giving 27 and 33; the cyclic regular five-tournament has \((15,120)\), giving 255 and 345. An ordered sum of \(b\) directed triples and \(c\) singleton blocks has \((H,F)=(3^b,12^b2^c)\), giving two more explicit rails on \(3b+c+3\) vertices (nonempty block assumed).

These are infinite explicit *strict* strong constructions, not a coverage proof of all odd Chan–Pak targets.
