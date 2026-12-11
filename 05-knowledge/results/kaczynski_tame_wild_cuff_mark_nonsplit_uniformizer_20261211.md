# A tame cuff can glue the uniformizer and root-of-unity marks nonsplit

Euler's two-mark splitting for a purely wild cyclotomic transport
has a different replacement when the transport has a tame part.

Let \(K=\mathbb Q_p(\zeta_{p^a})\) for \(p\) odd, let \(T=\sigma_b\)
have order \(m\) with nontrivial prime-to-\(p\) part, and let \(d>0\).
Put \(g=\gcd(d,m)\), \(r=d/g\), \(F=K^T\), \(E=K^{T^d}\).
Write \(W=\ker(\prod_{i=0}^{d-1}T^i)\) on \(O_K^\times\), and
\(B=\{u/T(u):u\in O_E^\times\}\), so \(B\subseteq W\). Then
\[
 W/B\simeq
    (\mathbb Z/g)_{p}\ \oplus\ \mu_{\gcd(d,p-1)}.
\]
Here the first summand is the wild uniformizer charge, and the second
is literally the residue of the unit. The norm map on the second
summand is raising to \(g\). Its kernel is \(\mu_{\gcd(g,p-1)}\):
**the tame part of the uniformizer charge is already inside the
residue group**, and need not split off from the norm target.

**Proof.** As in the three-cuff case, any kernel element is fixed
by \(T^d\); on \(E\) the cuff product equals \(N_{E/F}^r\). All fields
here are totally ramified over \(\mathbb Q_p\); their residue field is
\(\mathbb F_p\). Since \(T\) has a nontrivial tame part, \(F\) does
not contain \(\zeta_p\), and the roots of unity in its principal
units are trivial. Decompose a unit of \(E\) into its canonical
Teichmüller root of unity \(\xi\) and a principal unit \(v\).
The former is fixed by \(T\) and has cuff readout \(\xi^d\).
The readout of \(v\) is one if and only if its norm is one.
Every unit coboundary has trivial residue.

Applying cyclic Hilbert 90 to all the norm-one units of \(E\)
gives the valuation map onto \(\mathbb Z/g\) with exact kernel
\(B\), as in the earlier three-cuff proof. The principal norm-one
units give exactly the kernel of residue on that quotient. Residue
on all norm-one units surjects onto \(\mu_{\gcd(g,p-1)}\): the
inclusion in this group follows by reducing the norm, and a
Teichmüller root in this group already has norm one. The target
has order equal to the prime-to-\(p\) part of \(g\), since
\(g\mid(p-1)p^{a-1}\). The kernel of this residue is therefore the
\(p\)-primary part of \(\mathbb Z/g\). The canonical Teichmüller
decomposition now gives the stated direct sum. On the tame
residue factor the norm has the stated power map; the order
of its kernel follows also from \(g\mid d\).

**First nonsplit case.** Take \(p=5\), \(T\) complex conjugation,
and \(d=4\) in \(\mathbb Q_5(\zeta_5)\). Then \(g=2\) and \(r=2\).
The quotient is \(\mu_4\); the norm carries its fourth roots to
their squares, giving
\[
  1\longrightarrow\mu_2\longrightarrow\mu_4
    \xrightarrow{\xi\mapsto \xi^2}\mu_2\longrightarrow1.
\]
This is nonsplit. A norm target \(-1\) necessarily has residue
of order four in the comparison quotient, so it cannot be
recorded as an independent order-two bit alongside the tame
uniformizer class. This is a local test of the mark, not a global
absolute descent or approximation theorem.
