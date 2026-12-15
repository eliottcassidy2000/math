# Four-vertex Hamilton switches read both Rule 90 XOR and its overlap

Use vertices \(0,1,2,3\). Fix \(0\to1,\ 3\to1,\ 1\to2\). Let \(a=[2\to0]\), \(b=[2\to3]\), and \(c=[0\to3]\). Two directed triangles on the middle edge \(1\to2\) read \(a,b\) exactly; the third triangle, on \(\{0,2,3\}\), switches its cycle status when \(c\) is reversed exactly if \(a\oplus b=1\). The same physical flip does something stronger to the Hamilton tiling count.

| \(a,b\) | \(H(c=0)\) | \(H(c=1)\) |
| --- | --- | --- |
| \(0,0\) | 1 | 1 |
| \(0,1\) | 5 | 3 |
| \(1,0\) | 3 | 5 |
| \(1,1\) | 5 | 5 |

Enumerate the four-label permutations with the three fixed arcs. Equivalently
\[
(H(c)-1)/2=(a\lor b)+(1-c)b+ca.
\]
So the seam has exact signed response \(2(a-b)\). Define \(m=\min(H(0),H(1))\), \(g=|H(1)-H(0)|\). Then
\[
a\oplus b=g/2,\qquad a+b=(m-1)/2,\qquad ab=(m-1-g)/4.
\]
Thus the flip read gives the mod-two gate, while the minimum of the same two counts gives the sum *before* parity is taken. The ordered pair remembers both inputs separately. In particular XOR alone cannot distinguish \((1,1)\) from \((0,0)\), but their two Hamilton counts differ by four even when the seam response is identically zero. This uses a marked two-board comparison; no free Boolean operation on unmarked tournament isomorphism classes is assumed.

## At arbitrary scale

For centered Rule 90 on the infinite line, the support at time \(t\) of one impulse is a translate of \(2P_t\), where \(P_t=\{j:j\text{ is a binary submask of }t\}\). Two same-time impulses separated by an odd physical distance are in different parity classes and have no common sites. For even separation \(2s\), \(s\ge0\), let \(C_t(s)=|P_t\cap(P_t+s)|\). At each marked site feed the two impulse contributions into the two tournament triangles above. The seam-positive sites are exactly the Sierpiński symmetric difference; the double-present sites are exactly those with the equal pair \((5,5)\). The exact mass registers are
\[
\#\text{XOR active}=2^{1+\mathrm{popcount}(t)}-2C_t(s),\qquad
\#\text{cancelled pairs}=C_t(s).
\]
The two-board read also works for any two separately marked masks from overlapping windows; the supports need not be single impulses.

To evaluate \(C_t(s)\), scan the binary digits of \((t,s)\) least significant first. Keep the carry of \(x+s=y\), with \(x,y\subseteq t\). Start in carry zero and end in carry zero. Each digit has one transition matrix (rows old carry \(0,1\); columns new carry \(0,1\)):
\[
 M_{00}=\begin{pmatrix}1&0\\0&0\end{pmatrix},\
 M_{01}=\begin{pmatrix}0&0\\0&1\end{pmatrix},\
 M_{10}=\begin{pmatrix}2&0\\1&1\end{pmatrix},\
 M_{11}=\begin{pmatrix}1&1\\0&2\end{pmatrix}.
\]
This follows by choosing the bit of \(x\) and testing the computed bit of \(y\). It replaces an enumeration of exponentially many active Sierpiński sites by one bitwise transfer.

For \(s=2^j\), let \(r\) be the run of ones of \(t\) starting at digit \(j\) (zero if that digit is zero). Then
\[
C_t(2^j)=2^{\mathrm{popcount}(t)-r}(2^r-1).
\]
Indeed the binary word of length \(r\) on that run can be anything except all ones, which would carry out of the allowed run into a zero digit. Away from the run every active digit is unconstrained. For example \(t=15\) and \(s=1\) give 15 cancelled pairs and only two active XOR endpoints. The tournament comparison still sees all 15 sites with both incoming impulses.

## Relation to the \(1,1,1,5\) gluing

The [marked four-fiber Bott model](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/research/metagraph-four-fibers-bott-free-lift-two-mixed-generators.md) has a single allowable nonzero coarse binary line. On its four odd lifts, a coordinate sign flip swaps the two coarse gluing choices, while reversing two signs returns to the same choice. Periodically aligning names makes that accumulated swap an XOR. The Hamilton gadget is a separate exact representative of that same *binary comparison*: the equal pair \((5,5)\) additionally remembers the common event that cancels from the sign. It does not turn the coarse group into a free lift or replace the two mixed generators in the full eight-tile module. The archived [binary-shadow and mixed-mask test](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/research/bott-joint-diagonal-gluing-marked-shadow-radical.md) remains necessary for questions about actual determinant/quadratic gluings.

No result about actual consecutive prime height or absolute descent is inferred from the Rule 90 encoding.
