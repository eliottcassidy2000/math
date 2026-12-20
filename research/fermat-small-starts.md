# A small base point for a change in the moving flip test

Use \(n\ge33,\ k=2^n,\ Q=2^k,\ P=Q+1\) and the notation
\(u=27,\ y=3^{Q/(8k)},\ z=y^2,\ B=y^4,\ H=\langle2\rangle\)
of the [moving-site identities](fermat-flip-sites.md).
Assume \(P\) is composite and \(b=\operatorname{ord}_P(y)>1\).
Then \(b\) is odd, \(B^2\) has order \(b\), and
\(b<Q/(16k^2)\) by the [order bound](fermat-two-orbit-carries.md).
Write
\[
 \epsilon=270/\sqrt k+(1+\log k)/k<0.003,\qquad
 \eta=(1+\log k)/(2k).
\]
Here \(\log\) without a subscript is natural. The nonunit fraction
among nonzero residues is at most \(\eta\) by the
[uniform carry estimate](fermat-carry-uniform.md#4-back-to-the-actual-clock).

**PROVED under these hypotheses.**

* Both possible values of \(G_1\), the XOR of the first two
  moving single-flip answers, occur at positive units \(x\le Q/k\).
* Given \(2\le r\le b\) and **any** prescribed initial word of
  \(2r-2\) answers \(A_i\), there is a positive unit \(x\) where
  that word fails, with
  \[
       x\le \frac{2\delta'}{1-\delta'}\,\frac Qk,\qquad
       \delta'=1/r+\epsilon+\eta .
  \]
* For the more specific task of making a flip **change** its
  own global answer, the bound improves. For \(64\le r\le b\)
  put
  \[
    s=\lfloor r/2\rfloor,\quad m=r-s+1,\quad
    \delta=1/m+\epsilon,\qquad
    D=\left\lfloor \tfrac14\log_2(P/r)\right\rfloor .
  \]
  There is a positive unit
  \[
    \boxed{\ x\le 1+\frac{46\delta P}{D\sqrt r}\ }
    \quad\text{with}\quad
    d_{u z^i}(z^i x)=1\quad\text{for some }0\le i<2r-2.       \tag{1}
  \]
  For \(b\ge\lceil\sqrt k\rceil\), taking \(r=\lceil\sqrt k\rceil\)
  gives \(O(P/k^{7/4})\). Taking \(r=b\) in that range gives
  \(O(P/(\sqrt{kb}\log(P/b)))\).

These are bounds on the **base point** \(x\). The site actually
flipped is \(z^i xH\) and the corresponding global sum uses
translation \(u z^i\). The proof does not bound the positive
representative of that site or put \(i=0\). Everything below is
conditional on the specified composite branch.

## From a density deficit to a short representative

The answers \(A_i(x)\) are constant on doubling orbits. The
[moving-site identity](fermat-flip-sites.md) gives
\[
 G_j(x)=\bigoplus_{0\le i<2j}A_i(x)
       =c_j+h(ux)+h(B^{2j}ux).
\]
On units the signs of \(G_i+G_j\) have absolute mean at most
\(\epsilon\) for \(0\le i<j<b\). Prescribing the first \(2r-2\)
answers prescribes \(G_0,\ldots,G_{r-1}\). Multiply their signs
by the respective target signs. On a match the sum equals \(r\),
while its second moment is at most \(r+r(r-1)\epsilon\).
Thus the unit fraction of matches is at most \(1/r+\epsilon\).
The same estimate applies to prescribing any values of
\(h(ux)+h(B^{2j}ux)\) for that range of \(j\).

For uniform \(1\le x\le Q\), read the \(k\) bits of \(x-1\) in
order from the most significant bit and continue with their
complement. The \(k\) successive transition indicators including
the seam form a uniform binary word of odd parity. Indeed each
such word has two complementary preimages. Multiplying by 2
rotates the bits with the seam complement, so a run of \(d\)
equal bits permits a rotation beginning in \(d\) zeros. That
orbit meets \([1,2^{k-d}]\).

Let \(E_i\) prescribe a transition followed by \(d-1\)
nontransitions at cyclic position \(i\). For \(2d<k\) the
number \(Z\) of these events has mean \(\mu=k2^{-d}\) and
second moment at most \(\mu+\mu^2\). Overlapping events
exclude each other, and disjoint pairs fix fewer than \(k\)
coordinates, so are independent. Thus
\(\Pr(Z>0)\ge\mu/(1+\mu)\).
Choose the smallest dyadic power \(\mu>\delta'/(1-\delta')\).
The indicated \(d=n-\log_2\mu\) lies between 1 and \(2n\)
from the bounds on \(\delta'\). The covered fraction exceeds
the combined fraction of matching units and nonunits. Since
\(\mu\le 2\delta'/(1-\delta')\), this proves the arbitrary-word
claim.

For \(G_1\) use \(d=n\) and four terms of inclusion-exclusion.
The count of compatible sets of \(j\) positions is
\[
       N_j=\frac{k}{j}\binom{k-(d-1)j-1}{j-1}.
\]
Mark a starting position and distribute the \(k-dj\) spare
sites among \(j\) ordered gaps, then remove the mark.
For \(1\le j\le4\) each such choice has probability \(2^{-dj}\).
Consequently
\[
   \Pr(Z>0)\ \ge\ \sum_{j=1}^4(-1)^{j-1}N_j2^{-dj}
                  \ \ge\ 5/8-d/k .
\]
This exceeds \((1+\epsilon)/2+\eta\). Each value of \(G_1\)
therefore occurs at a unit with a rotation at most \(Q/k\).

## Why many phases improve the bound for an actual change

Put \(v=u^{-1}B^{-1}\), \(\tau(t)=h(t)+h(Bt)\).
The aligned change is
\[
         d_{u z^i}(z^i x)=\tau(vx)+\tau(B^i ux).
\]
If all \(2r-2\) changes vanish then \(h(B^{2j}ux)=h(ux)\)
for \(0\le j<r\), by adding successive pairs. The equalities
are preserved for \(0\le j<m\) when \(x\) is multiplied by
\(B^{2l}\) for any \(0\le l<s\). They are also preserved
by doubling. This is the extra information in the no-change
hypothesis. A general nonconstant prescribed word need not
remain the same under such shifts.

Let \(S=[1,T]\cap(\mathbb Z/P)^\times\), \(1\le T<P\) an
integer. If (1) fails throughout \(S\), the product set
\[
  \mathcal G S,\qquad
  \mathcal G=\{2^a B^{2l}:0\le a<D,\ 0\le l<s\}
\]
is contained in the shorter equality event of unit fraction
at most \(\delta\). Thus \(|\mathcal G S|\le\delta P\).
The two factors have coprime orders, and \(1\le D<k\).
Consequently \(g=|\mathcal G|=Ds\). We also have
\(|S|\ge (1-\eta)T\) since the same bound on the sum of
reciprocals of primes dividing \(P\) works on any initial
segment.

## Counting collisions by the shortest rational slope

For a ratio \(\gamma\in\mathcal G/\mathcal G\) count pairs in
\(S^2\) with \(y=\gamma x\bmod P\). The lattice of such
congruences has determinant \(P\). Let \(v\) be a shortest
nonzero lattice vector in the maximum norm and \(\lambda\)
its length. There is no pair if \(\lambda>T\).

If \(\lambda T\ge P/2\), the values of \(\det(v,(x,y))\)
are multiples of \(P\) of size at most \(2\lambda T\). There
are at most \(1+4\lambda T/P\) parallel lines, each with
at most \(1+T/\lambda\) points. This gives at most \(12T^2/P\)
pairs. Otherwise all pairs lie on the line of \(v\), hence
are integer multiples of \(v\) by minimality. There are at
most \(T/\lambda\) such pairs. When one exists we may take
both coordinates of \(v\) positive. They are units, and
coprime as ordinary integers since any common divisor would
be invertible modulo \(P\) and could be removed.

For these latter ratios we show
\[
                       \sum_\gamma 1/\lambda \le 13\sqrt h,
                  \qquad h=2s-1.                              \tag{2}
\]
There are at most \(2Dh\) ratios, each of the form \(2^a B^{2l}\)
with \(|a|<D,\ |l|<s\). Those of length
\(\lambda\ge\sqrt P/2^D\) contribute at most
\(2Dh\,2^D/\sqrt P\le\sqrt h\), by \(2D\le2^D\)
and \(2^{4D}\le P/r\).

For the shorter ratios use the reduced positive fraction
\(y/x\) of \(v\) and sort by \(e=v_2(y)-v_2(x)\). At fixed
\(l,e\) there is at most one ratio. Indeed two such fractions
differ modulo \(P\) by a power \(2^j\) with \(|j|<2D\).
Cross-multiplication gives positive integers below \(P\) on
both sides, so the equality holds over the rationals. Their
equal valuations force \(j=0\). Thus at fixed \(e\) the number
with \(\lambda\le W\) is at most \(\min(h,W^2 2^{-|e|})\),
using divisibility of one coordinate for the second bound.
Integrating this count against \(dW/W^2\) gives at most
\(2\sqrt h\,2^{-|e|/2}\). Summing over all integer \(e\)
gives less than \(12\sqrt h\), proving (2).

Each ratio has at most \(g\) representations by ordered
multipliers. The collision count of \((a,x)\mapsto ax\)
on \(\mathcal G\times S\) is consequently at most
\(12g^2T^2/P+13gT\sqrt h\). Cauchy–Schwarz now yields
\[
      (0.98-12\delta)gT\le13\delta P\sqrt h.
\]
Here \(m\ge33,\ \delta<1/33+0.003,\ s\ge0.49r,\ h\le r\).
Thus \(T\le46\delta P/(D\sqrt r)\). Taking the next integer
gives (1).
