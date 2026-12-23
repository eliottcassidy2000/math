# Two roots remove the logarithm from the three-tenths window

**PROVED with cited finite profiles.** There are absolute constants
\(C,\delta>0\) such that for every sufficiently large real \(X\),
every positive integer \(M\le X^\delta\) and odd \(z\), one may realize
ordinary tournament Hamiltonian path counts
\[
 L,\quad L+2,\qquad L\equiv z\pmod{4M},\qquad
                     |L-X|\ll M^C X^{3/10}.
\]
Both counts can be put strictly on either requested side of \(X\).
Both tournaments are strong, on the same \(O(\log X)\) vertices,
and differ by one apex contact. Alternatively one can have \(L,L+2,7L\)
simultaneously with the same guarantees on size, strength, residues and
precision, allowing up to three changed arcs between the first two.
The third count is on the corresponding side of \(7X\).
For a fixed modulus the error in both versions is \(O_M(X^{3/10})\).

The [earlier uniform estimate](chan-pak-uniform-three-tenths-window.md)
and the [polylogarithmic refinement](chan-pak-polylogarithmic-quotient-window.md)
controlled a different six-site switch by avoiding block boundaries
through a high finite difference. The latter bound has a factor
\((\ln X)^{199}\) and supplies a run restriction on a flank. Here we
change constructions. A nonintegral shift ensures at least one of the
two roots stays away from the boundary, and on the selected block the
entire error in the sum of the two factors is constant. We do not
impose the run restriction.

## Inherited formulas and a shorter scale interval

Use the [two contact pairs, (2)](chan-pak-23-pollock-contact-squares.md)
or the [two cores A and C](chan-pak-seven-unrestricted-cube-root.md).
Their ordinary lower counts on a positive binary address \(n\) are
\[
 L(n)=K+(h+t)n-\alpha[n\text{ odd}]-hP(n),\qquad
 P(0)=0,\quad P(2q+e)=P(q)+e(q+[q\text{ odd}])
\]
for \(e=0,1\), with the following parameters.

| Family | \(h\) | \(t\) | \(\alpha\) | \(K\) |
|---|---:|---:|---:|---:|
| 1030 | 9 | 41 | 2 | 23 |
| 013322 | 23 | 71 | 0 | 37 |
| A | 29 | 91 | 0 | 49 |
| C | 91 | 557 | 0 | 315 |

In the first pair double each binary digit to give letters 0 and 2,
then append one of the two endings in the table. Replacing the ending
by 1130 or 013222, respectively, adds exactly two. The first edit is
the \(1021\to1121\) seed after relabeling. In A and C the three counts
use marked cores at a common binary prefix. In every row
\(\gcd(h,t)=1\), and \(h>1\) is odd. These are the relevant conditions
on the two coefficients for avoiding block boundaries.

Choose \(m=2^w\) and \(c=1,2\) so that \(Y=\sqrt{cX/h}\) is inside
\[
                 (tm/h,(t/h+1)m)
\]
with a fixed positive margin proportional to \(m\). In the first row
replace the upper endpoint by \(45m/9\). Indeed the scales \(m^2/c\)
range over powers of two, and
\[
 41^2/9<71^2/23<45^2/9<2\cdot41^2/9<94^2/23,
 \qquad
 91^2/29<557^2/(8\cdot91)<120^2/29<2\cdot91^2/29<648^2/(8\cdot91).
\]
Both chains remain strict after a sufficiently small shrinkage.
This gives \(m\asymp\sqrt X\). The shortening in the first row
keeps the address odd at **both** roots.

For digits \(a_i\) indexed from the low end write
\(R(a)=\sum_{i\ge0}a_i 2^{-i-1}\).
Set \(n=mU+m-1-\operatorname{rev}_w(V)\) with \(U>0\) and
\(0\le V<m\), using exactly \(w\) digits in the reversal. As in the
[shifted product calculation](chan-pak-23-pollock-contact-squares.md),
\[
 x=U+1-1/m-R(V),\qquad y=tm/h+V+1-R(U),\qquad
                    L(n)=hxy+O(\log(2+n)).
\]
Indeed \(n=mx\), \(R(n)=1-1/m-V/m+R(U)/m\), and \(nR(n)-P(n)\)
has size \(O(\log(2+n))\) by summing the diagonal and lower terms in
the bit product and the adjacency bonuses in \(P\).

## Choosing the better of two roots

Let \(B=2^s\in[D X^{1/10},2D X^{1/10}]\) for a sufficiently large
absolute constant \(D\). Choose an integer \(j\) with
\[
       A=Bj+tm/h=2Y+\Theta(B),
       \qquad cU+V=Bj-1.
\]
There are three consecutive choices with \(B\le A-2Y\le4B\).
In the first row with \(c=1\), impose
\[
                  23+50(mBj-1)-2\equiv z\pmod3.
\]
This uses one of the three choices since \(3\nmid 50mB\).
It gives the required residue for every address used below.
Indeed \(n\equiv m(U+V+1)-1\bmod3\) by reversing with
\(2\equiv-1\bmod3\), and we will have \(V/m<4/9\), so that \(n\) is odd.

The proxy discriminant and the two roots in block units are
\[
           W=\sqrt{A^2-4Y^2}\asymp X^{1/4}\sqrt B,\qquad
           F_\pm=\frac{A\pm W}{2B}.
\]
The key point is
\[
 \|F_++F_-\|_{\mathbb R/\mathbb Z}=
 \left\|\frac{tm}{hB}\right\|_{\mathbb R/\mathbb Z}\ge 1/h .
\]
Here \(m/B\) is an integer power of two, hence coprime to \(h\).
Pick a sign \(\sigma\) for which \(F_\sigma\) is at distance at least
\(1/(2h)\) from the integers. Put \(I=\lfloor F_\sigma\rfloor\).
Throughout the block \(IB/c\le U<(I+1)B/c\) we have
\(cU=Y+O(W)\) and \(V=Y-tm/h+O(W)\), so all address constraints
and the asserted first-row parity hold for sufficiently large \(X\).

Write \(U=IB/c+u\), \(0\le u<B/c\). Then
\(V=B(j-1-I)+(B-1-cu)\), and
\[
 R(U)=R(u)+(c/B)R(I),\qquad
 R(V)=1-1/B-R(u)/c+R(j-1-I)/B .
\]
Consequently on this whole block the exact sum is
\[
 cx+y=A+\Delta,\qquad
 \Delta=\frac{c}{B}\big(1-R(I)-R(j-1-I)\big)-\frac{c}{m}.
\]
The displacement is \(O(1/B)\). **Retain it** in the quadratic.
The corrected root in block units
\[
     F_*=\frac{A+\Delta+\sigma\sqrt{(A+\Delta)^2-4Y^2}}{2B}
\]
satisfies
\[
           |F_*-F_\sigma|\ll\frac{\sqrt X}{B^2W}
                     \ll X^{1/4}B^{-5/2}\ll D^{-5/2}.
\]
The first bound follows by differentiating while the discriminant
square root stays comparable to \(W\), since \(\Delta=o(B)\).
The implicit constants are uniform over the four fixed rows for
large \(X\). Choose \(D\) so this is below \(1/(4h)\) throughout.
Thus \(x_*=BF_*/c\) is strictly inside the same block with clearance
\(\gg B\), and \(h x_*(A+\Delta-cx_*)=X\).
Since \(0\le x-U<1\), rounding to a nearby integer \(U\) costs
\(O(W)\) in the product, where \(W\asymp X^{3/10}\).
Discarding \(\Delta\) instead would have cost \(O(\sqrt X/B)\).

## Side and residue

For clarity let \(d=\lceil C_0\log_2(2M)\rceil\) with \(C_0\) large
and absolute. Decrease \(\delta>0\) so \(2^{d+8}=o(B)\) uniformly.
For a desired side \(\tau=+1\) above or \(-1\) below, start at
\[
                 U=\lfloor x_*\rfloor-\sigma\tau 2^{d+6}.
\]
Allow changes of the low \(d+4\) bits of \(U\), updating \(V\) by
the same sum equation. The displacement in \(U\) is less than
\(2^{d+4}\), so \(I\) and \(\Delta\) stay fixed. The derivative of
\(h x(A+\Delta-cx)\) at \(x_*\) is \(-\sigma h\) times the corrected
discriminant square root and stays comparable in magnitude and
unchanged in sign throughout this neighborhood. The signed distance
\(\tau(L-X)\) is therefore \(\asymp 2^d W\), even allowing for the
logarithmic error. This also places \(L+2\) on the same strict side.

The low \(s-\log_2 c\) bits of \(U\) appear in \(n\) in equal pairs
at positions \(w+i,w-c-i\), by the formula for \(V\).
For \(c=2\) the intervening central digit is zero. The conditions of the
[paired-bit residue proof, section 3](chan-pak-23-pollock-contact-squares.md)
hold with room for two more mirrored digits outside the changed band.
Toggle the central pair if needed to obtain \(z\bmod4\), then vary
pairs of depths \(4,\ldots,d+3\). Their contribution after division
by four is
\[
 h(-P(v)/2-2^{5+c}v^2)+\sum_{i=0}^{d-1}\ell_i v_i,\qquad
             v=\sum_{i=0}^{d-1}2^i v_i
\]
with integer coefficients \(\ell_i\). At any conductor \(Q\mid M\)
with \(Q\nmid h\), the [mixed-modulus bound (4)](chan-pak-binary-contact-windows.md)
applies at \(Q/\gcd(Q,h)\) with arbitrary linear phases.
For \(Q\mid h,\ Q>1\) the only tests are the linear coefficients
\((h+t)(2^{w+4+i}+2^{w-c-4-i})/4\bmod Q\). Two successive zeros
imply \(Q\mid3\), since the ratio of the two powers changes by four.
At \(Q=3\) the test is nonzero for \(c=2\), and the constant case
for \(c=1\) was arranged in choosing \(j\). Thus nonconstant character
means are \(O(2^{-\eta d})\) for an absolute \(\eta>0\). For the finite
exceptional conductors this follows by multiplying independent
single-bit means. Constant characters agree with the target. Fourier
inversion gives a positive proportion for sufficiently large \(C_0\),
since \(1/M\) exceeds the total error. This proves the assertions,
including a power range of moduli with no exclusion at seven.

## Exact-hit test and limitation

**PROVED for the selected blocks.** On every such block \(x\) increases
strictly with the address \(U\). In fact its variable part is
\(u+R(u)/c\), so adjacent increments are between \(1/B\) and 2.
Here the lower bound follows from \(0\le R(u)\le1-c/B\).
Across the whole block the derivative of the product has fixed
sign and magnitude \(\asymp W\), since \(B=o(W)\).
Consequently the actual heights are strictly monotone for large \(X\)
with gaps between \(\gg X^{1/5}\) and \(O(X^{3/10})\). Even the lower
gap dominates the \(O(\log X)\) perturbation.

An exact hit would need \(|x-x_*|\ll(\log X)/W=o(1/B)\). Only the
nearest available \(x\) need be tested, which can be found by binary
search and checked by the exact recurrence. This argument does not
guarantee a hit. In a dyadic target interval \([T,2T]\) there are only
\(O(T^{7/10})\) possible addresses selected by the construction even
before the residue test. The scales \(m,B\) each have boundedly many
options, \(j=O(T^{2/5})\), and for each \(j\) one has
\(|cU-(Bj+tm/h)/2|=O(T^{3/10})\). This quantifies the loss on the
near-balanced blocks alone. The unrestricted integer problem remains
**OPEN**.

**FINITE-EXACT companion.** The [checker](../04-computation/experiments/chan_pak_two_root_window.py)
uses integer arithmetic and rational reversed tails, checks all four
profiles from adjacency masks, and verifies both root choices,
the exact sum, specified residues, side, and spacing on finite samples.
The short bit searches in the examples are independent of the
asymptotic constant \(C_0\).

    python3 -B 04-computation/experiments/chan_pak_two_root_window.py
