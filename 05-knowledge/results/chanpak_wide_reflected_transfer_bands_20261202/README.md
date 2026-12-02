# Widened reflected transfers and an obstruction to cofinite coverage

Keep the [eight-site reflected cube](../chanpak_reflected_two_guard_carry_20261202/README.md), but replace the [adjacent carry](../chanpak_ternary_prescribed_carry_inverse_20261202/README.md) by any same-width displacement
\[
 (X,Y)\ \longmapsto\ (X+q,Y-q),\qquad 1\le q\le Y,\quad 0<Y<B=2^j.
\]
Both raw guards and the separate +2 arc are unchanged exactly when \(X+Y\) is odd or \(q\) is even: the guard formulas read \(X+Y\) and its sum of parities. If the prefix grows, leading-zero padding fixes the physical positions, but a spanning-cycle guard would require excluding that boundary. The examples below do not grow the prefix.

The least start for \(R=+2\) in this wider forward family is **18,525,947**, using \((X,Y,j,q)=(215,35,6,18)\). Both guarded gains are \(-72,196,-20,634\) on either board, and the actual inner arc still gives +2. This improves the least adjacent-carry start 260,525,225. For \(R=4672\), the least start is **66,464,849** with \(q=54\); the previous start 91,515,215 used \(q=1\). The exact billion-scale pair \(999,995,329\longrightarrow1,000,000,001\) still fails the same-width test in either orientation.

## Quadratic reflection and a complete short list

Let \(S=X+Y\) and \(\operatorname{rev}\) reverse the \(j\) bits of \(Y\). The base path count can be written
\[
 H(X,Y)=1136BX+368XY+923B+276S+196+E(X,Y),
\quad
 E=-71\operatorname{rev}Y+23\{F(X)+F(Y)+1-\mathbf1_{Y\ge B/2}\}.
\]
Here the cut formula uses \(F(2v+1)=F(v)\), \(F(2v)=F(v)+v+(v\bmod2)\), with \(0\le F(v)\le v\). Thus between any two points of the same fibre,
\[
 |E'-E|\le71(B-1)+23(S+1).
\]
(The additive constant 196 is obtained from \(37-71+23\cdot10\).) The change at displacement \(q\) is consequently
\[
 R=q[1136B+368(Y-X-q)]+E'-E.
\]
The real-valued quadratic envelope has vertex \(X_*=\tfrac12(S+71B/23)\) and sends \(X\) and \(2X_*-X\) to the same value. In the exact problem, put \(q_* = 71B/23+Y-X\), and \(M=(|R|+71(B-1)+23(S+1))/368\). Then \(q|q_*-q|\le M\). Every legal answer lies either within \(\sqrt M\) of zero or within \(\sqrt M\) of its reflected location \(q_*\); evaluate the exact formula to decide. This searches \(O(\sqrt B)\) shifts rather than \(B\) when \(S=O(B)\) and \(R=O(B)\). Macroscopic moves \(q\ge\epsilon B\) leave only \(O(1/\epsilon)\) candidates near the reflected point. This reflection is about the quadratic envelope, not an involution of the exact tournament height.

## A no-go for one fixed width and core, even with unbounded shifts

Eliminating \(q\) using \(q\ge1,\ 0\le Y-q<B\) gives
\[
 \frac{1042B-|R|-23}{391}\ \le X\le\
 \frac{1598B+|R|+23}{345}.
\]
Indeed, moving the error terms to the other side yields \((368q+23)X\ge(1136q-94)B-|R|-23\) and \((368q-23)X\le(1504q+94)B+|R|+23\). Divide by \(q\) and relax the bounds. This also gives an exhaustive finite scan for starts up to any given cap: \(H\ge71(16X+12)B\) bounds \(j,X\); within each \(S\) and parity chart, scan increasing \(X\) and look up the previously seen height \(H-R\). The replay stores all start positions of each height and verifies every reported pair using the original cut recurrence.

For \(B\ge\max(64,|R|+2)\), the two inequalities give \(2.6B\le X\le4.7B\). Substituting these, \(Y<B\), and \(0\le F\le\mathrm{id}\), gives the deliberately rounded bounds
\[
                      2800B^2\le H\le8000B^2 .
\]
In particular, for each fixed residual **all sufficiently large starts avoid entire intervals**
\[
                    (8000\cdot4^j,\ 11200\cdot4^j).
\]
The finitely many smaller widths have bounded starts by the same inequality. Testing reverse orientation only translates these excluded intervals by a fixed \(R\), and cannot remove their long interior. Any sequence of transfers that keeps the width and both guards fixed is subject to the same endpoint obstruction for a fixed nonzero net residual. So allowing every displacement, or composing them more cleverly, cannot give an eventual +2 predecessor at every height on this rail. This is not an ordinary Hamiltonian-path nonattainment theorem: it excludes only the specified edit with its two guards.

One useful additional freedom is to change the width while preserving the guards. Equality of the inner readings gives \(71(B'-B)+23(S'-S)=0\), so \(j'-j\equiv0\bmod11\) because 2 has order 11 modulo 23. Equality of the outer readings then asks for the same sum of parities. A width jump can leave the excluded-band argument, but its group of possible width changes starts at a factor of 2048. Changing the core can instead change the constants in the quadratic envelope itself. Neither option is an established repair.

## A different route to a genuine cofinite bound: multiplicative saturation

The [Chan–Pak problem](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) asks about ordinary path counts, for which guard preservation and +2 links are optional. The spectrum is multiplicatively closed by ordered joins: every spanning path first visits the entire first tournament and then the second, so their counts multiply. This yields the following independent threshold criterion. Assume all primes other than 2 and 7 are realized, together with \(49,343,63\). Let \(D\) be the set of odd primes \(p\ne3,7\) whose \(7p\) is not realized. If \(D\) is finite and for each \(p\in D\) some \(7p^{e_p}\) is realized, then **every odd integer strictly above**
\[
                     21\prod_{p\in D}p^{\,e_p-1}
\]
is realized. Conversely, cofiniteness would force both stated conditions on \(D\).

To prove sufficiency, values prime to 7 are products of realized primes. Values divisible by \(7^2\) use \(7^2\) and \(7^3\) to supply the entire 7-power. For a value with one factor 7, remove \(63\) if it is divisible by 9; otherwise remove a septuple of a good prime, or a certified \(7p^{e_p}\) if possible. Anything left unresolved has the form \(7\cdot3^\epsilon\prod_{p\in D}p^{f_p}\) with \(\epsilon\le1\) and \(f_p<e_p\), hence is bounded by the formula. Necessity for \(D\) follows by applying cofiniteness to \(7p\) and to the infinite ray \(7p^e\). This is a conditional bound, not a proof of its hypotheses. It replaces a demanding “+2 at every height” proof with exact ordinary counts at primes, their septuples, and finitely many prime-power exceptions. The two problems need not share the same witness.
