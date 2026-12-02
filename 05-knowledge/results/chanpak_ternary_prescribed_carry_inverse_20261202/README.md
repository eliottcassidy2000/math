# Prescribed starting heights in the reflected-carry family

The [reflected 1100 cube](../chanpak_reflected_two_guard_carry_20261202/README.md) can spend every signed even residual if it chooses its own starting height. Here we solve the inverse question **within the whole adjacent-carry family**: given an odd \(H\) and an even \(R\), find every board of the form studied here whose count starts at \(H\) and moves by \(R\), or certify there are none. This is a polynomial-in-bit-length test, not a sufficient condition for arbitrary \(H\). We also prove that for each fixed \(R\) the number of possible start heights up to \(N\) is \(\Theta_R(\sqrt N)\). The sparsity explains why a more powerful grammar is needed.

## Use a genealogy of widths and carries, not of tournaments

Hall's [genealogy of Pythagorean triads](https://www.cambridge.org/core/journals/mathematical-gazette/article/abs/232-genealogy-of-pythagorean-triads/D183610CF37AA65C1A4AFCCB3C8A9392) gives three children per primitive triple. The transferable idea is to find coordinates in which the branches are exhaustive and admit an increasing height, not to apply Hall's matrices to a tournament. Here the labels are width, valuations, and parity. They leave one increasing coordinate for each branch. The exact height determines which of three consecutive pieces to keep.

Write \(B=2^j,\ U=(16X+13)B-1-\operatorname{rev}_jY\), \(X\ge1,\ 1\le Y<B\). Require \(X+Y\) odd and move to \((X+1,Y-1)\). Both apex guard gains and the inner +2 arc retain their previous values. The leading width of \(X\) can grow by one: pad the earlier word with a leading zero, adding a source vertex. This preserves the path count but destroys its spanning cycle, so the spanning-cycle claim is **not** made at this exceptional boundary. If preserving that cycle is an extra guard, discard \(X+1\) a power of two. The replay tests path counts and the three physical **arc** gains; a shared leading coordinate can be included when representing each pair.

The base word satisfies
\[
 P=37+71U+23\{F(X)+F(Y)+16XY+12(X+Y)+10+1-\mathbf1_{Y\ge B/2}\}.
\]
Thus the lowest-bit term gains \(\delta=\mathbf1_{Y=B/2}\) at the carry.

* If \(X\) is even, write \(X=2z,\ Y=2k+1\). Then \(V=\Delta U=33B/2\). The equation is
\[
 33z+(z\bmod2)=33k+(k\bmod2)+(71V-R)/23+\delta .
\]
Here the boundary \(\delta=1\) is possible only if \(j=1\).
* If \(X\) is odd, write \(X+1=(2z+1)2^s,\ Y=(2k+1)2^t\) with \(s,t\ge1\), and \(a_b=30\cdot2^b+3\). Then \(V=(15\cdot2^{t+1}+3)2^{j-t-1}\) and
\[
 a_s z+(z\bmod2)=a_t k+(k\bmod2)+15(2^t-2^s)+(71V-R)/23+\delta .
\]
Here the boundary \(\delta=1\) occurs exactly when \(t=j-1\). For a check of the general valuation formula, write \(L=(2u+1)2^b\). The recurrence gives \(F(L-1)-F(L)=(3-2^{b+1})u+(u\bmod2)-2^b\). Apply this at \(Y\) and with opposite sign at \(X+1\), then add \(16(Y-X-1)\) from \(16XY\). This yields the equation above, including its two different valuations. The earlier theorem used only \(s=1\) and \(t=2,6,26\).

Reject \(71V-R\) indivisible by 23. In each parity pair the remaining condition for \(z\) is one linear congruence in \(k\), giving an empty set or an arithmetic progression with exact endpoints from the suffix-width and nonnegative-prefix constraints. Along such a progression \(X,Y\) both strictly increase, even though the residual move within any one pair decreases \(Y\). The rev term can cost at most \(B-1\) per step, but the \(16XB\) term gains at least \(16B\). Also \(0\le F(u)\le u\) by induction on the binary recurrence; \(16XY\) gains at least \(16(X+Y+1)\) per step, absorbing the worst loss from \(F(X)+F(Y)\). The last-bit term costs at most one. Thus the true integer height strictly increases. Two probes divide that progression into three consecutive pieces, with at most one possible piece thereafter. Residue classes alone would interleave and could not be pruned this way.

To exhaust the genealogy, \(H\ge71(16X+12)B\) bounds \(j\), and \(X\ge2^{s-1}\) bounds \(s\). The width bounds \(t\). At most four parity charts per triple \((j,s,t)\), and \(O(\log H)\) height probes per chart, give \(O((\log H)^4)\) probes in the worst case (each uses integer arithmetic on polynomially many bits). This is an exact search over indices, not enumeration of orientations or binary words.

## Why the tree is sparse at a fixed residual

For \(B\ge |R|+2\), the constant \((71V-R)/23+\delta\) lies between \(46B\) and \(52B\). In the odd-prefix case rewrite the left side plus \(15\cdot2^s\) as \(15(X+1)+3z+(z\bmod2)\), between \(15(X+1)\) and \(17(X+1)\); the corresponding right term lies between \(15Y\) and \(17Y\). The even-prefix case follows from the bounds \(16X\le33z+(z\bmod2)\le17X\) and \(0\le33k+(k\bmod2)\le17Y\). These give \(2B\le X\le5B\), hence \(1000B^2\le H\le11000B^2\). For \(B<|R|+2\) there are only finitely many candidates at fixed \(R\).

At a width \(B\), fixing \(s,t\) in the odd-prefix case leaves \(O(B/2^{\max(s,t)})\) possibilities because either strictly increasing coordinate determines the progression index. This count allows rounding to one uniformly, since \(2^s\le X+1\le5B+1\) and \(2^t<B\). There are at most four parity charts. Sum over \(s,t\) using \(\sum_{m\ge1}(2m-1)2^{-m}<\infty\). The even-prefix chart has \(O(B)\) possibilities as well. Summing the geometrically increasing widths through \(O(\sqrt N)\) proves the upper bound. For the lower bound use the previous theorem's fixed \(s=1,\ t\in\{2,6,26\}\) chosen for \(R\), and compatible \(j\bmod11\). For every sufficiently large such width at least one parity chart admits an entire progression of step 42 in \(k\), with \(\gg_R B\) admissible \(k\) even restricted to \(Y<B/2\); positivity of \(z\) holds for large \(B\). Those heights are distinct by monotonicity and are all \(\le11000B^2\). The largest such width below \(\sqrt{N/11000}\) is a fixed fraction of \(\sqrt N\). This proves the matching lower bound. Removing prefix length changes has no effect on the lower bound because \(s=1\) and large \(X\) cannot have \(X+1\) a power of two.

## Exact outputs and limits

The replay checks 4,940 small transitions in both parity charts and certifies least starting heights in the **forward** adjacent-carry family (reverse direction is tested by asking for \(H+R,-R\)). For \(R=2\), the least start is **260,525,225**, at \(j=8,\ X=835,\ Y=56\), with retained gains \(-270844,-77384,+2\). The former example started at 15,451,788,427. For \(R=4672\), the least forward start is **91,515,215**. The earlier pair \(999,995,329\) to \(1,000,000,001\) is absent in both directions in this family. Neither nonmembership result rules out other motif positions, other transfers, or another core.

The lesson from primitive triples is to separate generation from inversion. Even the exhaustive ternary search here cannot fill the gaps between its own branches. To reach arbitrary prescribed starts, one needs a denser source of residual edits than adjacent carry at fixed \(R\), rather than more depth in the same tree.
