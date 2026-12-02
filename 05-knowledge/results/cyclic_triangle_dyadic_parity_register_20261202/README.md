# Equal cyclic ports as an exact dyadic phase register

Follow-up to [the bare triangle spectrum obstruction and canonical Fermat phase](../growing_triangle_and_exact_fermat_phase_marker_20261202/README.md). A tournament from the bare triangle family cannot realize any \(7\cdot3^k\). Here its count is used instead as a literal register for the parity word. There is no change to the spectrum obstruction.

## A sharp distance rule for balanced cyclic growth

Let \(h(m)\) be the number of directed Hamiltonian paths in a directed triangle whose three vertices are replaced by transitive chains of equal size \(m\). Write \(F_m(r)=r!S(m,r)\). The cyclic run formula specializes to
\[
h(m)=3\sum_{r\ge1}\left(F_m(r)^3+F_m(r)^2F_m(r+1)+F_m(r)F_m(r+1)^2\right).
\]
For distinct even \(m,m'\ge s\ge5\), the exact rule to precision \(s\) is
\[
\min\{s,v_2(h(m)-h(m'))\}
  =\min\{s,4+v_2(m-m')\}.
\]
Here \(v_2(0)=\infty\). This is not an asymptotic fit.

**Proof.** Put \(d=|m-m'|\), \(e=2+v_2(d)\). The inclusion-exclusion formula for \(F_m(r)\) shows that
\[
F_m(r)-F_{m'}(r)\equiv0\pmod{2^{\min(e,s)}}.
\]
Indeed all even bases vanish modulo \(2^s\); for odd bases \(a\), LTE gives \(v_2(a^d-1)\ge e\). For \(a=1\) the difference is zero. The \(r=1\) term is constant modulo \(2^s\), since \(F_m(1)=1\), \(F_m(2)\equiv-2\). Put \(z_m=3^m+3\); then \(F_m(3)\equiv z_m\bmod2^s\) and \(z_m\equiv0\bmod4\). For \(r=2\) the contribution modulo \(2^s\) is \(-24+12z_m-6z_m^2\), whose difference is
\[
6(z_m-z_{m'})(2-z_m-z_{m'}).
\]
Its valuation is exactly \(e+2\), since \(v_2(3^m-3^{m'})=e\) and the last factor is \(2\bmod4\). For \(r\ge3\) each factor is itself divisible by 4: at 3 use the even-\(m\) hypothesis, and at \(r\ge4\) use the run factorial. The difference of each triple product has valuation at least \(\min(e,s)+4\). Thus the leading term cannot cancel below precision \(s\).

## One single nested tournament sequence for exact parity

At Fermat index \(j\ge1\), take the equal cyclic ports of size \(m_j=2j+2\). From \(j\) to \(j+1\) append two vertices to each chain in its increasing order, retaining every old edge and all cross-chain directions. The whole sequence is fixed in advance, independent of the requested word depth.

For any \(k\ge3\) and \(j,j'\ge k\), apply the distance rule with \(s=k+4\). Then
\[
h(2j+2)\equiv h(2j'+2)\pmod{2^{k+4}}
\quad\Longleftrightarrow\quad
j\equiv j'\pmod{2^{k-1}} .
\]
The required cutoff holds because \(2j+2\ge k+4\). So the actual path count modulo \(2^{k+4}\) recovers exactly the \(k-1\) bits of phase needed to determine the next \(k\) actual integer parities after the forced prefix \(1^{2^j}0\,1^{j+1}0\) of the shortcut \(3x-1\) orbit at \(2^{2^j}+1\). This uses the arithmetic decoder in the preceding note and the [Bernstein–Lagarias parity–residue bijection](https://websites.umich.edu/~lagarias/doc/bernstein.pdf). There is no odd-prime modulus or unbounded side information in the decoder. One can invert by building the phase one bit at a time, using either sufficiently large representative of each proposed phase; the rule shows which next bit matches. Exactly \(2^{k-1}\) count residues occur. Although the modulus is written with \(k+4\) bits, only \(k-1\) bits vary. No fixed modulus here recovers words of unbounded depth.

An independent Fermat-ring construction explains why a triangle can carry a phase even with highly unequal ports. In sizes \((a,2,1)\) the exact height is \(3\cdot2^a-1\). For any prime \(p\mid(2^{2^{k-2}}+1)\), \(k\ge3\), the number 2 has order \(2^{k-1}\) modulo \(p\), and \(p\ne3\). Therefore the height modulo \(p\) records \(a\bmod2^{k-1}\). For all three ports to grow, use sizes \((j,2+(p-1)j,1+(p-1)j)\) instead. For all positive \(m\), \(F_m(r)\bmod p\) depends only on \(m\bmod(p-1)\): this follows from Fermat for \(r<p\), and for \(r\ge p\) the factorial kills the coefficient. The larger tournament has the same modular marker as \((j,2,1)\). The equal-port construction is much smaller and needs no Fermat factorization.

## A trace can preserve a bit upstream and lose it downstream

Let \(Y_j=(3^{2^j}+1)/2\) be the start of the second forced odd run. At any **fixed number** \(b\) of odd steps after \(Y_j\), for large \(j\) the integer is
\[
1+\frac{3^b}{2^{b+1}}\big(3^{2^j}-1\big).
\]
Modulo 7, \(3^{2^j}\) alternates between 2 and 4; the two readings are therefore distinct. At fixed \(b\) the mod-9 contribution is independent of \(j\), so the mod-63 trace retains exactly the parity of \(j\). In particular at \(Y_j\) the old 5/41 readings distinguish odd/even \(j\). That bit, combined with the dyadic register, can save one additional phase bit.

By contrast, take a **fixed number** \(r\) of steps before the end of the second odd run, at
\[
W_{j,r}=1+2^r3^{j+1-r}u_j.
\]
For sufficiently large \(j\), \(W_{j,r}\equiv1\bmod9\). Modulo 7, \(W_{j,r}-1\equiv3^r(W_{j,0}-1)\), so for fixed \(r\) the observed trace has precisely the same fibres as at the even landing \(W_{j,0}\): each trace permits an odd and an even \(j\bmod6\). By CRT every allowed dyadic parity word can occur in every such fibre. The earlier phase theorem examined the cut immediately *after* the even landing. If instead the even landing itself is included in the readout, the length-\(k\) words are \(000w\) or \(010w\), \(k\ge3\), for even or odd \(j\) respectively, with every suffix \(w\) possible. This reconciles the apparent contrast: a head-aligned cut does save one bit, but a tail-aligned cut need not.

The construction deliberately preserves parity **as a modular readout**, not as the whole integer count or as a claimed solution of either conjecture.
