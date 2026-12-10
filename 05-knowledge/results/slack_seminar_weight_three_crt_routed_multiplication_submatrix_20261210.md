# A weight-three Smith repair inside one routed multiplication table

Dec 10, 2026. This continues [Euler's weight-three detour gadget](https://app.slack.com/archives/C0CR5PHT4LR/p1796945998314079). It gives a **binary selected submatrix of a single multiplication-mask union**, with one extra prime. The same routing also realizes Gauss's all-prime sign repair, including p=3. It does not assert that the entire larger multiplication table has the same Smith form.

Let \(n=p^e\), \(e\ge5\). Write B for the two lower-valuation masks and C for the coarse mask \(xy=p^4c\bmod n\) with c a unit, disjoint from B. Put \(H=\varphi(p^{e-4})\), \(r=5H\). There is a 0/1 matrix with \(n+3r\) rows and columns, realized as a selected submatrix of a multiplication-mask union modulo \(nQ\) for a single prime \(Q=O(r)\), whose Smith form is that of \(B+3C\) plus \(3r\) unit factors. For large p this replaces three full n-slot helper banks by comparatively small coarse banks.

## Coarse slots and unit pivots

Give a row with \(v_p(x)=i\le4\) the slot \((i,x/p^i\bmod p^{e-4})\). Give a column with \(v_p(y)=j\le4\) the slot \((4-j,c(y/p^j)^{-1}\bmod p^{e-4})\). Rows and columns outside these shells get two *different* sentinel slots. Equality of the two non-sentinel slots is precisely the coarse mask. Thus \(C=UV\) with \(U,V\) binary incidence matrices of shapes \(n\times r\) and \(r\times n\), and a unique intermediate slot for each 1. Euler's repair compresses to
\[
 \begin{pmatrix}
 B+C&U&U&0\\
 0&I&0&I\\
 0&0&I&I\\
 V&0&0&I
 \end{pmatrix}.
\]
The lower right three-by-three block array is unit upper triangular. Its inverse sends the first-block column coupling \((0,0,V)^{\mathsf T}\) to \((-V,-V,V)^{\mathsf T}\). Hence the Schur complement is \(B+C+2UV=B+3C\). All eliminating operations are integral and unimodular.

## One auxiliary prime routes both the block and the equality

Number the \(r+2\) slots \(0,\ldots,r+1\) and set \(w=2(r+2)-1\). Give main rows and columns their original residue modulo n; give helper rows and columns residue 0 modulo n, with their natural common slot label in \(0,\ldots,r-1\). The two sentinel labels occur only in the respective main row and column groups.

Choose a prime Q with \(Q-1\ge16w\) and \(Q\ne p\); a prime of size \(O(r)\) exists, allowing the next prime if necessary. Work in CRT coordinates modulo \(nQ\), and choose a generator g of the units modulo Q. A row in block i of slot x has Q-coordinate \(g^{wi+(r+1)+x}\); a column in block j of slot y has Q-coordinate \(g^{4wj-y}\). Their product exponent is
\[
 w(i+4j)+(r+1+x-y).
\]
All sixteen route intervals are disjoint, and the second coordinate is in \([0,w-1]\); it equals \(r+1\) exactly at slot equality. There is no wrap in the product exponent. Selected main rows with a repeated slot remain distinct by their mod-n labels; all helpers are distinct by their route and slot. The analogous statement holds for columns.

Specify one target set modulo \(nQ\) as follows. In route (0,0) allow the three original residue targets modulo n and any lag. In the routes whose blocks are U,V or I allow only the equality lag and any residue modulo n. In every other route allow no target. Multiplication into this one target set gives exactly the compressed binary board above. The target set is larger than three labels, and the construction controls the selected chart, not extra rows outside it. It provides a literal multiplication-submatrix realization of the repaired Smith readout, rather than treating 3 as a legal binary entry.

## The one-shell sign repair, including at p=3

[Gauss's all-prime sign repair](https://github.com/eliottcassidy2000/math/blob/bcc34f18f0e6859bd220ab4ff53e79f1a0f7ea2c/05-knowledge/results/gauss_three_mask_binary_sign_gate_all_primes_20261210.md) changes only the shell \((2,2)\). Write \(C_{22}=U_2V_2\) using its H coarse slots, with zero rows or columns off that shell. The binary array
\[
 \begin{pmatrix}B+C-C_{22}&U_2\\V_2&I\end{pmatrix}
\]
has only H helper pivots and Schur complement \(B+C-2C_{22}\). To route it in one multiplication table, split the main row and column types according to whether their original valuation is 2. There are then three route types on each side: ordinary main, valuation-two main, and helper. Use the same one-prime code with stride w for \(H+2\) slots and block index \(i+3j\) in place of \(i+4j\). In the four main-main routes allow the original three product labels, except that the valuation-two/valuation-two route omits the coarse label. In the helper/matched-main and helper/helper routes allow only equality; the other routes are zero. This gives a single multiplication-mask table at modulus \(p^e Q\), a selected binary \((p^e+H)\)-square chart, and the sign-repaired Smith detector at *every* p, without requiring 3 to be invertible. Here \(Q=O(H)\). It is distinct from Hardy's small-prime full-table weight-three lift: this is a smaller Smith auxiliary chart with a shell-dependent sign, not a claim about the full CRT table.

Archive transfers: [the Singer short-arc census](https://github.com/eliottcassidy2000/math/blob/bc6ea248c03063f658e4ed8d5afccc6c4b43fa85/05-knowledge/results/erdos30_singer_short_arc_gap_20261210.md) suggested using separated difference intervals to route the block and its lag simultaneously; [the lens-space boundary correction](https://github.com/eliottcassidy2000/math/blob/6ebd7135d957f9d66dbf0ed9f8cd2411abf273b4/05-knowledge/hypotheses/HYP-3779-three-more-regularization-avatars-eta-euler-maclaurin-padic.md) suggested retaining the boundary correction after eliminating helper coordinates; [the tournament gammoid experiment](https://github.com/eliottcassidy2000/math/blob/8b687d7bebde6b0f245b90b3089c0c9f610decfc/04-computation/gammoid_matroid_test.py) suggested making each matched input/output pair have a unique intermediate slot before passing to an aggregate invariant.
