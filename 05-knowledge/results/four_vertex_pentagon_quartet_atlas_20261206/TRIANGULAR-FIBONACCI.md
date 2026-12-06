# Why 105 and 120 coincide twice, and why their joint return is 840

This combines the [old 105/120 clock comparison](../105_research_atlas_20261018f.md#5-why105-pair-addresses-do-not-carry-the-same-dynamics-as105-triples), the [105→210 golden/Pell construction](../golden_105_210_pell_packing_20261204/README.md), and the [new carry \(5\to15\to120\)](SIGNED-SIX.md).

## The adjacent coincidence is unique

Keep two blocks of sizes \(a,b>0\) and grow the third through \(r,r+1>0\). Write \(s=a+b,\ p=ab\). An unrestricted pair on the \(s+r\) labels gives \(\binom{s+r}{2}\) possibilities; one choice from each block gives \(pr\). The earlier atlas recorded the two equalities for \(a=3,b=5\). In fact these are the **only** positive integer block sizes for which the equality can hold at two consecutive \(r\)'s.

Subtract the equalities at \(r\) and \(r+1\): \(s+r=p\), since the added vertex contributes exactly \(s+r\) new pairs, while the added third-block label contributes exactly \(p\) transversals. Substitution into the first equality yields \(\binom p2=p(p-s)\), or \(p=2s-1\). Thus \((a-2)(b-2)=3\), whose only positive-operand solution up to exchange is \((a,b)=(3,5)\). Then \(r=7\). Hence
\[
 (3,5,7)\ \longrightarrow\ (3,5,8),\qquad
 105=\binom{15}{2},\quad 120=\binom{16}{2}.
\]
The difference \(15\) is both the last row's new pair count and the old transversals' cross-section \(3\cdot5\). The final triple is Fibonacci because the next block \(8\) equals \(3+5\). Conversely an equality specifically at \(r=a+b\) again forces \(ab=2(a+b)-1\), so \(3,5,8\) is the only positive **addition triple** with this exact pair/transversal collision, without assuming the Fibonacci sequence in advance. This is a statement about cardinalities; the older orbit obstruction still rules out an equivariant bijection of pair addresses with the triple clock.

This aligns directly with the carry from the signed-six note: \(T_5=15,\ T_{15}=\binom{16}{2}=120\). The preceding triangular value is \(T_{14}=105\), and the same \(15\) is the gap between them. In particular \(105+120=15^2\): two adjacent triangular layers complete a square, but only the blocks \(3,5\) have this additional transversal reading at both layers.

## All coincidences when the first two block sizes are successive Fibonacci numbers

In a different question, the actual positive integers which are both Fibonacci and triangular are only \(1,3,21,55\), by [Luo Ming](https://fq.math.ca/Scanned/27-2/ming.pdf). Neither 105 nor 120 is a Fibonacci number. Their Fibonacci structure is in the factors, not in the height.

For \(a=F_i,b=F_{i+1}\) with positive \(a,b\), solving \(\binom{a+b+r}{2}=abr\) for any positive integer \(r\) gives the complete list
\[
(a,b,r;\mathrm{count})=(3,5,7;105),\ (3,5,8;120),\ (5,8,3;120),\ (5,8,52;2080).
\]
For a proof, set \(f(r)=(s+r)(s+r-1)-2pr\). Then \(f(2)=(a-b)^2+3s+2>0\). Cassini gives \(b^2-ab-a^2=(-1)^i\), so
\[
 f(3)=2a^2-3ab+(-1)^i+5s+6.
\]
For \(a\ge8\) successive Fibonacci numbers have \(3a/2\le b\le2a\), by the recurrence (the ratio transforms as \(z\mapsto1+1/z\)). Hence \(f(3)\le-5a^2/2+15a+7<0\). One root then lies strictly between 2 and 3, and the sum of the two roots is an integer, so neither is integral. The remaining pairs \((1,1),(1,2),(2,3),(3,5),(5,8)\) give the displayed list directly. The new one is \(2080=\binom{65}{2}=5\cdot8\cdot52\); its sibling root 3 reads 120, but its roots are no longer neighbors.

## Synchronize, rather than equate, the two clocks

The old 105-clock is the transversal action of cycles \(3,5,7\), and the 120-clock uses \(3,5,8\). The common \(3,5\) coordinates give a shared phase mod 15. A pair of phases \(x\bmod105,\ y\bmod120\) is attainable by one clock time iff \(x=y\bmod15\). Indeed take \(k=x+105t\) with \(t=7(y-x)/15\bmod8\). There are exactly
\[
 \frac{105\cdot120}{15}=\operatorname{lcm}(105,120)=840
\]
compatible states, and synchronized translation is a single cycle on them. Over each shared phase, keep one 7-address and one 8-address. The corresponding transversal on four independent disjoint blocks has sizes \(3,5,7,8\), supported on 23 sites. The minimal carrier for a cyclic permutation of order 840 indeed needs \(3+5+7+8=23\) sites by the same coprime-block splitting argument as the old 105 atlas. This is an extra label set for a *joint* clock; it is not a claim about the particular 23-point Mathieu action considered elsewhere.

**840 is already on the Pell side of the same older session.** That move doubles \(105=T_{14}\) to \(210=T_{20}\), so \((20,21,29)\) is right, and Gaussian squaring gives \((41,840,841)\). Thus the very same 840 is simultaneously \(8\cdot105\), \(7\cdot120\), and the doubled-angle triangle's even leg \(4\cdot210\). The next Pell triangle \((119,120,169)\) reads 120 directly as an even leg, but its own area is 7140, not 120. These are compatible arithmetic readings of the same integers, not an identification of geometric rotation with CRT time.

This extends the old lesson about marked support: the triangular pair set counts all choices of two labels; the synchronized clock must retain the shared phase and both nonshared coordinates. Counting the same number of states does not tell us which of those choices can carry a full return. [Exact replay](triangular-fibonacci-replay.js) checks the finite cases and the joint CRT clock.
