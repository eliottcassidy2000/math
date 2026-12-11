# A translated diamond's odd-clock cancellation, and an exact two-depth read

This combines the seminar's translated-diamond generating function with its facet-character and erosion calculations. Unlike checkerboard cancellation, generic translation does not remove this odd-clock signal at every radius. Exactly one residue class loses it, and the next erosion always reads it there.

Let coprime positive integers \(p,q\) be fixed, \(0<\alpha,\beta<1\), and set
\[
D_R=\{(x,y)\in\mathbb Z^2:p|x-\alpha|+q|y-\beta|\le R\},\quad
u=p\alpha+q\beta,\quad M=\max(p,q).
\]
Let \(m\ge3\) be odd with \(\gcd(m,pq)=1\), \(z\) a primitive \(m\)-th root, \(L=mpq\), and \(S_R(z)=\sum_{D_R} z^{-px-qy}\). For every integer \(R\ge 0\),
\[
(1-z)[S_{R+L}(z)-S_R(z)]
=m\big[z^{-R-\lfloor u\rfloor}-z^{R+1-\lceil u\rceil}\big].
\]
Thus the linear Fourier term vanishes exactly when \(2R\equiv \lceil u\rceil-\lfloor u\rfloor-1\pmod m\). The bounded residual on this progression need not vanish. The entire leading term is \(R/(pq)\) times the bracket divided by \(1-z\), with bounded error. An integral translation of coordinates simply supplies the corresponding character factor.

**Proof.** Split at \(x=0,1\) and \(y=0,1\), and use nonnegative integer offsets within each sector. The northeast generating function in the radius variable \(t\) is
\[
\frac{z^{-p-q}t^{\lceil p+q-u\rceil}}
 {(1-t)(1-z^{-p}t^p)(1-z^{-q}t^q)}.
\]
The southwest one is \(t^{\lceil u\rceil}/[(1-t)(1-z^pt^p)(1-z^qt^q)]\). The other sectors use opposite signs in the two variable factors. A repeated root shared by variable factors is unique when it exists, since \(\gcd(p,q)=1\). It occurs at \(z\) in northeast and \(z^{-1}\) in southwest. In mixed sectors it would force \(z^{2pq}=1\), impossible. None of the variable factors vanishes at 1. All poles have order dividing \(L\). Each sector fraction is proper: its numerator degree is at most \(p+q\), whereas the denominator degree is \(1+p+q\).

The coefficients of \((1-t/z)^{-2}\) and \((1-tz)^{-2}\) are respectively \(z^{-\lfloor u\rfloor}/[pq(1-z)]\) and \(z^{-\lceil u\rceil}/[pq(1-z^{-1})]\), by taking the limit after canceling the double pole. Therefore the lag \(L\) difference erases all simple-pole contributions, and multiplies each double-pole coefficient contribution by \(L\). This yields the formula, including at small nonnegative radii.

**Exact residue version.** If \(C_R\) is the vector counting residues \(-px-qy\bmod m\), and \(\tau e_j=e_{j+1}\), then
\[
(1-\tau)(C_{R+L}-C_R)=m(e_{-R-\lfloor u\rfloor}-e_{R+1-\lceil u\rceil}).
\]
In fact the proof for a primitive root also works for every nontrivial root whose order divides \(m\): poles still have order dividing \(L\), all nontrivial orders are coprime to \(pq\), and the lag is still \(L\). Both sides have coordinate sum zero, so finite Fourier inversion proves the integral identity. There is a literal two-address correction after subtracting the cyclic neighbor. On the cancellation class the residue increment is uniform.

**Two depths.** Manhattan erosion by one is exactly \(D_{R-M}\), since the diamond is the intersection of four strips with outer supports \(M\) per unit of Manhattan radius. Define \(J_R=(S_{R+L}-S_R)/L\). In the system
\[
J_R=A z^{-R}+B z^R,\qquad
J_{R-M}=A z^{-R}z^M+B z^Rz^{-M},
\]
both individual facet readings are recoverable: the determinant for the two products is \(z^{-M}-z^M\ne0\). This is the marked endpoint analogue of resolving a mixed or canceled comparison: take a lag to discard periodic remainder, then one erosion to make the missing direction observable. For any nontrivial \(m\)-th root, the two depths cannot both cancel, because \(2M\) is a unit modulo its order. In particular, for fixed parameters at least one of the two raw Fourier reads has magnitude \(\gg R\) for all sufficiently large \(R\).

There were 1,344 integer residue-vector comparisons in the exact check, across four moduli, five weight pairs before the coprimality filter, and six fractional centers. [Replay](../../03-artifacts/scripts/hadamard_translated_diamond_two_depth_check_20261211.py).
